#!/usr/bin/env python3

from math import log as ln
from math import ceil, log2, floor
import argparse

# Size of the FFT buffer in bytes on SCARI
FFT_LENGTH = 4096


def calc_df(sample_rate: float) -> float:
    # Frequency delta in the linear region
    return sample_rate / FFT_LENGTH


def calc_pqram_info(
    sample_rate: float, pgram_bpo: float
) -> tuple[float, float, float, float, int, float]:

    # Number of linear bins
    N = ceil(pgram_bpo / ln(2))

    df = calc_df(sample_rate)

    # First bin center frequency
    first_center = 2 * df

    # Linear cutoff frequency counting from zero
    # this is the highest linear frequency before going into the log domain
    cutoff = df * N

    n_log_bins = ceil(pgram_bpo * log2(FFT_LENGTH / (2 * N)))

    max_freq = sample_rate / 2

    return N, df, first_center, cutoff, n_log_bins, max_freq


def calc_dt(sample_rate: float, pgram_dt: float) -> float:
    df = calc_df(sample_rate)
    quantized_dt = 0.5 / df

    # Calculate the nearest quantized time delta
    return round(pgram_dt / quantized_dt) * quantized_dt


def freq_to_index(
    pgram_bpo: float, f: float, df: float, N: float, cutoff: float
) -> int:
    ret = f / df - 2
    if f >= cutoff:
        ret = N - 2 + pgram_bpo * log2(f / (N * df))
    # Because each bin is located around its center frequency,
    # round to the nearest int
    return round(ret)


def calculate_min_max_idx(
    sample_rate: float, pgram_bpo: float, pgram_fmin: float, pgram_fmax: float
) -> tuple[int, int]:
    n_lin_bins, df, first_center, cutoff, n_log_bins, max_freq = calc_pqram_info(
        sample_rate, pgram_bpo
    )

    n_total = int((n_lin_bins - 2) + n_log_bins)

    pgram_fmin = max(pgram_fmin, first_center - 0.5 * df)
    pgram_fmax = min(pgram_fmax, max_freq)

    imin = freq_to_index(pgram_bpo, pgram_fmin, df, n_lin_bins, cutoff)
    imax = freq_to_index(pgram_bpo, pgram_fmax, df, n_lin_bins, cutoff)

    return max(imin, 0), min(imax, n_total - 1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--fs", default=31250.0, type=float, help="Sample rate in samples per second"
    )
    parser.add_argument(
        "--bpo",
        default=48.0,
        type=float,
        help="Bins per octave in the log-spaced region",
    )
    parser.add_argument(
        "--dt", default=1.0, type=float, help="Desired output rate in seconds"
    )
    parser.add_argument(
        "--fmin", default=0, type=float, help="Minimum frequency of interest"
    )
    parser.add_argument(
        "--fmax", default=0xFFFFFFFF, type=float, help="Maximum frequency of interest"
    )
    a = parser.parse_args()
    sample_rate, pgram_bpo, pgram_dt, fmin, fmax = a.fs, a.bpo, a.dt, a.fmin, a.fmax

    N, df, first_center, cutoff, n_log_bins, max_freq = calc_pqram_info(
        sample_rate, pgram_bpo
    )
    dt_achieved = calc_dt(sample_rate, pgram_dt)

    imin, imax = calculate_min_max_idx(sample_rate, pgram_bpo, fmin, fmax)

    print(
        "%u linear bins at %.5f Hz spacing from %.5f to %.3f Hz inclusive with %d log bins and a max freqency of %.3f"
        % (N - 2, df, first_center, cutoff, n_log_bins, max_freq)
    )
    print("every %.5f seconds" % dt_achieved)
    print("Minimum band idx in PGRAM message to send %u" % imin)
    print("Maximum band idx in PGRAM message to send %u" % imax)


main()
