"""Create constant-amplitude, constant-phase-velocity gamma controls.

The input file HW10.csv is expected to contain time in the first column and
ten signals in the remaining columns. For every signal, this script:

1. extracts the 30-60 Hz gamma-band component;
2. estimates its dominant gamma frequency;
3. sets the amplitude to the mean Hilbert envelope;
4. replaces the original amplitude envelope with a constant;
5. replaces the original phase trajectory with a linear phase trajectory;
6. matches each control to the full input energy over the sampled interval.

The output HW_gamma10-2.regenerated.csv has the same layout as HW10.csv. The reconstructed
signals contain no original theta-dependent gamma-amplitude modulation and no
original theta-dependent timing or instantaneous-frequency modulation.
"""

from pathlib import Path

import numpy as np
from scipy.signal import butter, sosfiltfilt


# -----------------------------------------------------------------------------
# User settings
# -----------------------------------------------------------------------------

ROOT = Path(__file__).resolve().parent
INPUT_FILE = ROOT / "HW10.csv"
OUTPUT_FILE = ROOT / "HW_gamma10-2.regenerated.csv"

GAMMA_BAND = (30.0, 60.0)
FILTER_ORDER = 4

# Ignore filter-edge regions when estimating amplitude and carrier phase.
EDGE_SECONDS = 0.25


# -----------------------------------------------------------------------------
# Signal-processing functions
# -----------------------------------------------------------------------------

def bandpass_filter(signal, fs, band, order=4):
    """Extract a frequency band using a zero-phase Butterworth filter."""
    sos = butter(
        order,
        band,
        btype="bandpass",
        fs=fs,
        output="sos",
    )
    return sosfiltfilt(sos, signal)


def dominant_frequency(signal, fs, band, analysis_mask):
    """Return the strongest discrete Fourier frequency within a band."""
    analysis_signal = np.asarray(signal[analysis_mask], dtype=float)
    analysis_signal = analysis_signal - np.mean(analysis_signal)

    window = np.hanning(len(analysis_signal))
    spectrum = np.fft.rfft(analysis_signal * window)
    frequency = np.fft.rfftfreq(len(analysis_signal), d=1.0 / fs)
    power = np.abs(spectrum) ** 2

    band_mask = (
        (frequency >= band[0])
        & (frequency <= band[1])
    )

    if not np.any(band_mask):
        raise ValueError(
            f"No Fourier frequencies were found inside {band[0]}-{band[1]} Hz."
        )

    band_indices = np.flatnonzero(band_mask)
    peak_index = band_indices[np.argmax(power[band_mask])]
    return float(frequency[peak_index])


def estimate_phase_offset(signal, time, carrier_frequency, analysis_mask):
    """Estimate the phase of the gamma carrier by complex projection."""
    angular_frequency = 2.0 * np.pi * carrier_frequency
    reference = np.exp(-1j * angular_frequency * time[analysis_mask])
    coefficient = np.sum(signal[analysis_mask] * reference)
    return float(np.angle(coefficient))


def create_constant_gamma(signal, time, fs, gamma_band, analysis_mask):
    """Extract gamma and remove its amplitude and phase/frequency modulation."""
    centered_signal = np.asarray(signal, dtype=float) - np.mean(signal)

    gamma = bandpass_filter(
        centered_signal,
        fs,
        gamma_band,
        order=FILTER_ORDER,
    )

    carrier_frequency = dominant_frequency(
        gamma,
        fs,
        gamma_band,
        analysis_mask,
    )

    from scipy.signal import hilbert
    gamma_analytic = hilbert(gamma)
    gamma_amplitude  = np.abs(gamma_analytic)
    constant_amplitude = np.mean(gamma_amplitude[analysis_mask])

    phase_offset = estimate_phase_offset(
        gamma,
        time,
        carrier_frequency,
        analysis_mask,
    )

    linear_phase = (
        2.0 * np.pi * carrier_frequency * time
        + phase_offset
    )

    constant_gamma = constant_amplitude * np.cos(linear_phase)

    return constant_gamma, carrier_frequency, constant_amplitude


# -----------------------------------------------------------------------------
# Main workflow
# -----------------------------------------------------------------------------

def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    data = np.loadtxt(INPUT_FILE, delimiter=",")

    if data.ndim != 2 or data.shape[1] < 2:
        raise ValueError(
            "HW10.csv must contain time in column 1 and signal columns after it."
        )

    time = data[:, 0]
    signals = data[:, 1:]

    time_step = np.median(np.diff(time))
    if not np.isfinite(time_step) or time_step <= 0:
        raise ValueError("The time column must be finite and strictly increasing.")

    if not np.allclose(np.diff(time), time_step):
        raise ValueError("The time column must be uniformly sampled.")

    fs = 1.0 / time_step
    nyquist = fs / 2.0

    if GAMMA_BAND[1] >= nyquist:
        raise ValueError(
            f"Gamma upper bound {GAMMA_BAND[1]} Hz must be below "
            f"the Nyquist frequency {nyquist} Hz."
        )

    edge_samples = int(round(EDGE_SECONDS * fs))
    if 2 * edge_samples >= len(time):
        raise ValueError("EDGE_SECONDS is too large for the signal duration.")

    analysis_mask = np.zeros(len(time), dtype=bool)
    analysis_mask[edge_samples:-edge_samples] = True

    gamma_controls = np.zeros_like(signals)
    carrier_frequencies = np.zeros(signals.shape[1])
    mean_envelopes = np.zeros(signals.shape[1])

    for column in range(signals.shape[1]):
        (
            gamma_controls[:, column],
            carrier_frequencies[column],
            mean_envelopes[column],
        ) = create_constant_gamma(
            signals[:, column],
            time,
            fs,
            GAMMA_BAND,
            analysis_mask,
        )

    # Reconstruct the per-channel energy scaling observed in the archived inputs.
    # With a common sampling interval the dt factors cancel in the ratio.
    gain = np.sqrt(np.sum(signals**2, axis=0) / np.sum(gamma_controls**2, axis=0))
    gamma_controls *= gain
    print("Energy matching gains:", gain)
    output_data = np.column_stack([
        time,
        gamma_controls,
    ])

    np.savetxt(
        OUTPUT_FILE,
        output_data,
        delimiter=",",
        fmt="%.15g",
    )

    archive = ROOT / "HW_gamma10-2.csv"
    if archive.exists():
        expected = np.loadtxt(archive, delimiter=",")
        print("Maximum absolute difference:", np.max(np.abs(expected - output_data)))
        np.testing.assert_allclose(output_data, expected, atol=1e-7, rtol=0)
    print(f"Input: {INPUT_FILE}")
    print(f"Output: {OUTPUT_FILE}")
    print(f"Sampling frequency: {fs:.3f} Hz")
    print(f"Signals processed: {signals.shape[1]}")
    print(f"Gamma band: {GAMMA_BAND[0]:.1f}-{GAMMA_BAND[1]:.1f} Hz")

    for column, (frequency, envelope) in enumerate(
        zip(carrier_frequencies, mean_envelopes),
        start=1,
    ):
        print(
            f"Signal {column:02d}: "
            f"carrier={frequency:.4f} Hz, mean envelope={envelope:.6g}"
        )


if __name__ == "__main__":
    main()
