# M-Dwarf Flare and Rotation Analysis Using TESS Photometry: Summer of 2026 Independent Research Project
#
# Sullivan Dillon
# Second Year Astronomy Major
# University of Maryland
# ===========================================================
#
# For each star in STAR_CATALOG:
#    1. Downloads and cleans a TESS light curve, sector by sector  and drops any sector that's anomalously noisy
#    2. Detects flares as brightness spikes above noise level
#    3. Estimates how often flares happen per day
#    4. Estimates the star's rotation period with a Lomb-Scargle periodogram with a bootstrap error bar and a per-sector cross-check 
#    5. Estimates the energy released by each flare
#    6. Fits a power law to the flare energies where the number of flares depends the flare size
#
# Run with:
#    python flare_analysis.py                 # default, 50 bootstraps
#    python flare_analysis.py --bootstrap 10   # faster, rougher error bars
#
# For each star this saves a light curve plot, a periodogram plot, an FFD plot, and CSVs of detected flares. 
# At the end it saves a sample_summary.csv comparing every star plus a summary plot

import argparse
import os
import time
import numpy as np
import pandas as pd
import matplotlib
HAS_DISPLAY = False
if not HAS_DISPLAY:
  matplotlib.use("Agg")
import matplotlib.pyplot as plt  
import lightkurve as lk 
from astropy.timeseries import LombScargle  

# 1. SET UP
# =====================================================================
STAR_CATALOG = {
  95431305: {"name": "AD Leo", "L_star_erg_s": 1.9e31},
  "TOI-2221": {"name": "AU Mic", "L_star_erg_s": 3.78e32},
  "TRAPPIST-1": {"name": "TRAPPIST-1", "L_star_erg_s": 1.89e30},
  # published rotation period is ~40-44 days, outside the default window
  "TOI-1796": {"name": "GJ 436", "L_star_erg_s": 9.22e31,"period_range": (25.0, 60.0)},
  # published rotation period is ~83 days, outside the default window
  388857263: {"name": "Proxima Centauri", "L_star_erg_s": 5.80e30,"period_range": (20.0, 120.0)},
  # add more stars here
}

OUTDIR = "outputs" # csv
FIGDIR = os.path.join(OUTDIR, "figs")   # plots/figures

# flare detection
SIGMA_THRESHOLD = 4      # a point counts as a flare point if it's this many sigma above the median flux
GAP_MINUTES = 10          # flare points closer together than this get pulled into one event
MIN_FLARE_POINTS = 2     # need at least this many grouped points to count as a real flare and not just a noisy cadence

# cleaning
SECTOR_CLIP_SIGMA = 6    # sigma clip when cleaning each sector

# flattening windows: each sector gets flattened twice, once
# with a short sharp window for flare detection so flares don't get
# smoothed into the trend, and once with a wide window sized to the
# star's rotation search ceiling so real rotation survives the flatten
# instead of getting divided away
FLARE_FLATTEN_WINDOW_DAYS = 0.5
FLATTEN_WINDOW_PERIOD_MULT = 3   # rotation window = this many x max search period

# Lomb-Scargle
MIN_PERIOD_DAYS = 0.5    # search floor
MAX_PERIOD_DAYS = 15.0   # search ceiling
N_BOOTSTRAP = 50         # bootstrap resamples for period error bars
HARMONIC_POWER_RATIO = 0.8   
FAP_THRESHOLD = 0.01     
AGREEMENT_TOL = 0.25     
BOUNDARY_GUARD = 1.15    

# flare frequency distribution power-law fit
MIN_FLARES_FOR_FFD = 5   # need at least this many flares to try a fit,


# 2. SUPPORTING STUFF
# =====================================================================

def search_target_string(star_id):
    if isinstance(star_id, int):
        return f"TIC {star_id}"
    return str(star_id)


def deduplicate_search_results(search):
    table = search.table
    if "sequence_number" in table.colnames:
        sectors = [int(s) for s in table["sequence_number"]]
    else:
        sectors = [int(str(m).split()[-1]) for m in table["mission"]]
    exptimes = table["exptime"]

    best_idx_per_sector = {}
    for i, (sec, exp) in enumerate(zip(sectors, exptimes)):
        if sec not in best_idx_per_sector:
            best_idx_per_sector[sec] = i
        else:
            current_best_exp = exptimes[best_idx_per_sector[sec]]
            if abs(exp - 120) < abs(current_best_exp - 120):
                best_idx_per_sector[sec] = i

    keep_indices = sorted(best_idx_per_sector.values())
    n_dropped = len(table) - len(keep_indices)
    if n_dropped > 0:
        print(f"  Found {n_dropped} duplicate cadence products for a sector "
              f"already in the search results, keeping the 120s"
              f"version where possible")
    return search[keep_indices]


def show_figure(filename_stub):
    if HAS_DISPLAY:
        plt.show()
    else:
        os.makedirs(FIGDIR, exist_ok=True)
        path = f"{FIGDIR}/{filename_stub}.png"
        plt.savefig(path, dpi=150, bbox_inches="tight")
        print(f"saved figures to {path}")
    plt.close()


# 3. DOWNLOAD AND CLEAN
# =====================================================================

def download_and_clean(star_id, star_name, max_period_days=MAX_PERIOD_DAYS):
    target = search_target_string(star_id)
    print(f"  Searching MAST for {target}") # so i know its all working

    # most stars have 2 min SPOC data, fainter targets fall back to lower cadence TESS-SPOC or QLP
    search = None
    for author in ("SPOC", "TESS-SPOC", "QLP"):
        search = lk.search_lightcurve(target, mission="TESS", author=author)
        if len(search) > 0:
            if author != "SPOC":
                print(f"  No SPOC data available, using {author} instead")
            break
    if search is None or len(search) == 0:
        raise RuntimeError(f"No TESS light curves found for {target}")

    search = deduplicate_search_results(search)

    print(f"  Found {len(search)} sectors")
    t0 = time.time()
    lc_collection = search.download_all(quality_bitmask="hardest")
    print(f"  Download complete ({time.time() - t0:.1f}s). Cleaning and "
          f"flattening each sector individually and stitching")

    # flatten one sector at a time, not the whole stitched curve at once
    desired_window_days = FLATTEN_WINDOW_PERIOD_MULT * max_period_days
    print(f"  Flatten windows: {FLARE_FLATTEN_WINDOW_DAYS:.2f} d (flares) / "
          f"{FLATTEN_WINDOW_PERIOD_MULT}x the {max_period_days:.1f} d search "
          f"ceiling = {desired_window_days:.1f} d (rotation; both windows "
          f"clipped per-sector if a sector is shorter than that)")

    def _flatten_to_window(base_lc, window_days, cadence_days):
        # convert days to cadences and clip to fit the sector 
        window_points = int(round(window_days / cadence_days))
        window_points = max(window_points, 5)
        max_allowed = len(base_lc) - 1 if len(base_lc) % 2 == 0 else len(base_lc)
        clipped = window_points > max_allowed
        if clipped:
            window_points = max_allowed
        if window_points % 2 == 0:
            window_points -= 1
        window_points = max(window_points, 5)
        flattened = base_lc.flatten(window_length=window_points)
        return flattened, window_points * cadence_days, clipped

    cleaned = []
    for sector_lc in lc_collection:
        lc = sector_lc.remove_nans()
        if len(lc) < 2:
            continue
        lc = lc.normalize()
        lc = lc.remove_outliers(sigma=SECTOR_CLIP_SIGMA)
        cadence_days = np.median(np.diff(lc.time.value))

        # flatten the same cleaned sector twice on the same time base
        lc_flare, flare_window_days, _ = _flatten_to_window(
            lc, FLARE_FLATTEN_WINDOW_DAYS, cadence_days)
        lc_rot, rot_window_days, rot_clipped = _flatten_to_window(
            lc, desired_window_days, cadence_days)

        t_sec = lc_flare.time.value
        sector_num = lc_flare.meta.get("SECTOR", "unk")
       
        resid_std = np.nanstd(lc_flare.flux.value)
        cleaned.append({
            "sector": sector_num, "lc_flare": lc_flare, "lc_rot": lc_rot,
            "std": resid_std, "t_min": t_sec.min(), "t_max": t_sec.max(),
        })
        clip_note = " (clipped to fit this sector)" if rot_clipped else ""
        print(f"    Sector {sector_num}: flare-window residual std = {resid_std:.5f} "
              f"[flare window = {flare_window_days:.2f} d, rotation window = "
              f"{rot_window_days:.1f} d{clip_note}]")

    if not cleaned:
        raise RuntimeError(f"No usable sectors left for {star_name} after cleaning")

    # drop any sector whose noise is a clear outlier so one bad sector can't skew the threshold
    stds = np.array([c["std"] for c in cleaned])
    if len(stds) > 1:
        med_std = np.median(stds)
        mad_std = np.median(np.abs(stds - med_std))
        robust_sigma = 1.4826 * mad_std
        bad_thresh = med_std + 5 * robust_sigma if robust_sigma > 1e-8 else med_std * 4
    else:
        bad_thresh = np.inf

    kept = [c for c in cleaned if c["std"] <= bad_thresh]
    dropped = [c for c in cleaned if c["std"] > bad_thresh]
    for c in dropped:
        print(f"  Sector {c['sector']} noise (std={c['std']:.5f}) is far "
              f"above the other sectors, excluding it now.")
    if not kept:
        raise RuntimeError(f"All sectors for {star_name} were flagged as anomalously noisy")
    print(f"  Keeping {len(kept)}/{len(cleaned)} sectors after the noise check")

    # sector gaps aren't observed time so they don't count toward the baseline
    observed_baseline_days = sum(c["t_max"] - c["t_min"] for c in kept)
    print(f"  Observed baseline: {observed_baseline_days:.2f} d (sum of kept "
          f"sectors' spans, excluding gaps)")

    lc_flare_clean = lk.LightCurveCollection(
        [c["lc_flare"] for c in kept]).stitch(corrector_func=lambda x: x)
    lc_rot_clean = lk.LightCurveCollection(
        [c["lc_rot"] for c in kept]).stitch(corrector_func=lambda x: x)
    resolved_tic_id = None
    try:
        resolved_tic_id = int(lc_flare_clean.meta.get("TICID"))
    except (TypeError, ValueError):
        pass

    time_arr = lc_flare_clean.time.value
    flux = lc_flare_clean.flux.value
    time_arr_rot = lc_rot_clean.time.value
    flux_rot = lc_rot_clean.flux.value
    # both arrays should share the same time base just in case
    if time_arr_rot.shape != time_arr.shape or not np.allclose(time_arr_rot, time_arr):
        raise RuntimeError(
            f"Flare-window and rotation-window time arrays diverged for "
            f"{star_name}  can't safely align the two flattened arrays."
        )

    plt.figure(figsize=(10, 5))
    plt.plot(time_arr, flux, ".", ms=2)
    plt.xlabel("Time (BTJD)")
    plt.ylabel("Normalized flux")
    plt.title(f"{star_name}: cleaned TESS light curve")
    show_figure(f"{star_name.replace(' ', '')}_lightcurve")

    return time_arr, flux, flux_rot, observed_baseline_days, kept, resolved_tic_id


# 4. FLARE DETECTION
# =====================================================================

def detect_flares(time_arr, flux):
    median_flux = np.nanmedian(flux)
    std_flux = np.nanstd(flux)
    threshold = median_flux + SIGMA_THRESHOLD * std_flux

    is_flare_point = flux > threshold
    flare_times = time_arr[is_flare_point]
    flare_fluxes = flux[is_flare_point]

    columns = ["flare_id", "peak_time_BTJD", "peak_flux", "amplitude", "duration_minutes"]
    if len(flare_times) == 0:
        return pd.DataFrame(columns=columns), median_flux, is_flare_point

    gap_days = GAP_MINUTES / (24 * 60)
    starts_new_event = np.diff(flare_times) > gap_days
    group_id = np.concatenate(([0], np.cumsum(starts_new_event)))

    events = []
    dropped_singletons = 0
    kept_point_mask = np.zeros(len(flare_times), dtype=bool)
    for gid in np.unique(group_id):
        in_group = group_id == gid
        t_group = flare_times[in_group]
        f_group = flare_fluxes[in_group]
        if len(t_group) < MIN_FLARE_POINTS:
            dropped_singletons += 1
            continue
        kept_point_mask |= in_group
        peak_idx = np.argmax(f_group)
        events.append({
            "flare_id": len(events) + 1,
            "peak_time_BTJD": t_group[peak_idx],
            "peak_flux": f_group[peak_idx],
            "amplitude": f_group[peak_idx] - median_flux,
            "duration_minutes": (t_group.max() - t_group.min()) * 24 * 60,
        })

    if dropped_singletons > 0:
        print(f"  Dropped {dropped_singletons} single-cadence candidates "
              f"(< {MIN_FLARE_POINTS} points above {SIGMA_THRESHOLD} sigma) "
              f" likely just noise")

    # only kept events should count as flare points downstream a dropped singleton is just noise
    is_flare_point = np.zeros_like(is_flare_point)
    idx_all = np.flatnonzero(flux > threshold)
    is_flare_point[idx_all[kept_point_mask]] = True

    return pd.DataFrame(events, columns=columns), median_flux, is_flare_point


def flare_rate_with_error(n_flares, baseline_days):
    rate = n_flares / baseline_days
    rate_err = np.sqrt(max(n_flares, 1)) / baseline_days
    return rate, rate_err


# 5. ROTATION PERIOD (LOMB-SCARGLE)
# =====================================================================
# this section checks whether the peak's 2x shorter harmonic is also strong, runs the periodogram separately on each sector for agreement 

def _best_period_with_harmonic_check(frequency, power, min_period):
    best_i = np.argmax(power)
    best_period = 1 / frequency[best_i]
    best_power = power[best_i]

    half_period = best_period / 2
    if half_period >= min_period:
        half_i = np.argmin(np.abs((1 / frequency) - half_period))
        if power[half_i] >= HARMONIC_POWER_RATIO * best_power:
            return 1 / frequency[half_i], power[half_i], True

    return best_period, best_power, False


def rotation_period_with_error(time_nf, flux_nf, star_name, n_bootstrap=N_BOOTSTRAP, min_period=MIN_PERIOD_DAYS, max_period=MAX_PERIOD_DAYS):
    t0 = time.time()
    frequency, power = LombScargle(time_nf, flux_nf).autopower(
        minimum_frequency=1 / max_period,
        maximum_frequency=1 / min_period,
        method="fast",
    )
    best_period, best_power, harmonic_swapped = _best_period_with_harmonic_check(
        frequency, power, min_period
    )
    print(f"  Main periodogram complete ({time.time() - t0:.1f}s). "
          f"Period = {best_period:.4f} d. Starting {n_bootstrap} bootstrap "
          f"resamples for uncertainty")
    if harmonic_swapped:
        print(f"  The peak at 2x this period was also strong"
              f" using the shorter period.")

    plt.figure()
    plt.plot(1 / frequency, power)
    plt.axvline(best_period, color="red", linestyle="--", label=f"P = {best_period:.3f} d")
    plt.xlabel("Period (days)")
    plt.ylabel("Power")
    plt.title(f"{star_name}: Lomb-Scargle periodogram")
    plt.legend()
    show_figure(f"{star_name.replace(' ', '')}_periodogram")

    t0 = time.time()
    rng = np.random.default_rng(42)
    n = len(time_nf)
    boot_periods = []
    for i in range(n_bootstrap):
        idx = rng.integers(0, n, n)
        t_b, f_b = time_nf[idx], flux_nf[idx]
        try:
            freq_b, power_b = LombScargle(t_b, f_b).autopower(
                minimum_frequency=1 / max_period,
                maximum_frequency=1 / min_period,
                method="fast",
            )
            p_b, _, _ = _best_period_with_harmonic_check(freq_b, power_b, min_period)
            boot_periods.append(p_b)
        except Exception:
            continue

    period_err = np.std(boot_periods) if boot_periods else np.nan
    print(f"  Bootstrap complete ({time.time() - t0:.1f}s). "
          f"Period uncertainty = {period_err:.4f} d")
    return best_period, period_err


def build_rotation_exclusion_mask(time_arr, flux, flare_mask, flare_catalog, kept_sectors, decay_buffer_factor=3.0, min_buffer_days=30 / 1440):
    exclude = flare_mask.copy()
    for _, row in flare_catalog.iterrows():
        dur_days = max(row["duration_minutes"] / 1440.0, min_buffer_days)
        lo = row["peak_time_BTJD"] - dur_days
        hi = row["peak_time_BTJD"] + decay_buffer_factor * dur_days
        exclude |= (time_arr >= lo) & (time_arr <= hi)

    for c in kept_sectors:
        in_sector = (time_arr >= c["t_min"]) & (time_arr <= c["t_max"])
        rest = in_sector & ~exclude
        if not np.any(rest):
            continue
        med = np.nanmedian(flux[rest])
        std = np.nanstd(flux[rest])
        exclude |= in_sector & (flux > (med + 3 * std))

    return ~exclude


def typical_flare_interval_days(flare_catalog):
    if len(flare_catalog) < 3:
        return None
    peak_times = np.sort(flare_catalog["peak_time_BTJD"].values)
    return float(np.median(np.diff(peak_times)))


def per_sector_rotation_periods(kept_sectors, time_arr, flux, nonflare_mask, min_period=MIN_PERIOD_DAYS, max_period=MAX_PERIOD_DAYS):
    results = []
    for c in kept_sectors:
        in_sector = (time_arr >= c["t_min"]) & (time_arr <= c["t_max"])
        sel = in_sector & nonflare_mask
        t_nf, f_nf = time_arr[sel], flux[sel]
        if len(t_nf) < 20:
            continue

        span = t_nf.max() - t_nf.min()
        max_p = min(max_period, span / 2)  # can't measure a period longer than half the span for it
        if max_p <= min_period:
            continue

        ls = LombScargle(t_nf, f_nf)
        freq, power = ls.autopower(
            minimum_frequency=1 / max_p, maximum_frequency=1 / min_period, method="fast"
        )
        best_p, best_power, _ = _best_period_with_harmonic_check(freq, power, min_period)
        fap = ls.false_alarm_probability(best_power, method="baluev")
        results.append({"sector": c["sector"], "period": best_p, "span": span, "fap": fap})
        print(f"    Sector {c['sector']}: independent period = {best_p:.3f} d "
              f"(span {span:.1f} d, FAP={fap:.2e})")

    return results


def _largest_agreement_cluster(sector_results, tol=AGREEMENT_TOL):
    periods = np.array([r["period"] for r in sector_results])
    order = np.argsort(periods)
    sorted_p = periods[order]

    best_start, best_end, start = 0, 0, 0
    for end in range(len(sorted_p)):
        while (sorted_p[end] - sorted_p[start]) / np.median(sorted_p[start:end + 1]) >= tol:
            start += 1
        if end - start > best_end - best_start:
            best_start, best_end = start, end

    cluster_idx = order[best_start:best_end + 1]
    cluster = [sector_results[i] for i in cluster_idx]
    outliers = [r for r in sector_results if r not in cluster]
    return cluster, outliers


def check_rotation_alias(kept_sectors, star_name, stitched_period, time_arr, flux,
                          nonflare_mask, flare_catalog,
                          min_period=MIN_PERIOD_DAYS, max_period=MAX_PERIOD_DAYS):
# Checks the stitched period against independent per-sector periods and decides which one to trust if either 
    print(f"  Running independent per-sector periodograms to check the "
          f"{stitched_period:.2f} d stitched-curve result for a window-"
          f"function alias")
    sector_results = per_sector_rotation_periods(
        kept_sectors, time_arr, flux, nonflare_mask,
        min_period=min_period, max_period=max_period
    )

    resolution = {
        "sector_results": sector_results,
        "period": stitched_period,
        "source": "stitched",
        "confirmed": False,
    }

    significant = [r for r in sector_results if r["fap"] < FAP_THRESHOLD]
    n_dropped = len(sector_results) - len(significant)
    if n_dropped > 0:
        print(f"  Dropping {n_dropped} sectors with FAP >= {FAP_THRESHOLD} "
              f" before checking agreement.")

    if len(significant) < 2:
        print(f"  VERDICT: only {len(significant)} sectors had a significant "
              f"independent peak not enough to cross-check agreement. "
              f"Treating the {stitched_period:.2f} d stitched-curve period as unconfirmed.")
        return resolution

    cluster, outliers = _largest_agreement_cluster(significant)
    if outliers:
        print(f"  sectors {[o['sector'] for o in outliers]} don't agree "
              f"with the rest and are treated as outliers.")

    if len(cluster) < 2:
        periods_str = ", ".join(f"{r['period']:.1f}d" for r in sector_results)
        print(f"  VERDICT: independent sectors DISAGREE (periods: {periods_str}). "
              f"Treating the {stitched_period:.2f} d stitched-curve period as unconfirmed.")
        return resolution

    periods = np.array([r["period"] for r in cluster])
    med_indep = np.median(periods)
    spread = (periods.max() - periods.min()) / med_indep if med_indep > 0 else np.inf
    print(f"  {len(cluster)} independent sectors AGREE on a period near "
          f"{med_indep:.2f} d (spread {spread * 100:.0f}%).")

    if med_indep < min_period * BOUNDARY_GUARD:
        print(f"  CAUTION: this agreed-upon period ({med_indep:.3f} d) sits right "
              f"at the search floor ({min_period} d) more likely leftover "
              f"noise than real rotation. NOT treating this as confirmed.")
        return resolution

    flare_interval = typical_flare_interval_days(flare_catalog)
    flare_collision = (
        flare_interval is not None and flare_interval > 0
        and abs(med_indep - flare_interval) / flare_interval < 0.5
    )
    if flare_collision:
        print(f"  CAUTION: this agreed-upon period ({med_indep:.3f} d) is close "
              f"to the typical time between flares ({flare_interval:.3f} d). "
              f"NOT treating this as confirmed rotation.")
        return resolution

    print("  This is real evidence of rotation, independent of sector sampling gaps.")
    resolution["confirmed"] = True
    indep_err = (periods.max() - periods.min()) / 2.0  # rough error bar for it

    if abs(stitched_period - med_indep) / med_indep > 0.25:
        print(f"   the stitched multi-sector result ({stitched_period:.2f} d) "
              f"does NOT match this independently-confirmed period ({med_indep:.2f} d) "
              f"likely a window-function alias; using {med_indep:.2f} d instead.")
        resolution["period"] = med_indep
        resolution["period_err"] = indep_err
        resolution["source"] = "independent_sectors"
    else:
        resolution["period_err"] = indep_err

    return resolution


# 6. FLARE ENERGY
# =====================================================================

def estimate_flare_energies(flare_catalog, time_arr, flux, median_flux, L_star):
    cadence_days = np.median(np.diff(time_arr))
    cadence_seconds = cadence_days * 86400

    energies = []
    for _, row in flare_catalog.iterrows():
        t_peak = row["peak_time_BTJD"]
        half_duration_days = max(row["duration_minutes"] / (24 * 60), cadence_days) / 2
        in_flare = np.abs(time_arr - t_peak) <= 3 * half_duration_days  # for rise/decay

        excess = np.clip(flux[in_flare] - median_flux, 0, None)  # ignore dips
        energy_erg = np.sum(excess * L_star * cadence_seconds)
        energies.append(energy_erg)

    flare_catalog = flare_catalog.copy()
    flare_catalog["energy_erg"] = energies
    return flare_catalog


# 7. FLARE FREQUENCY DISTRIBUTION POWER-LAW FIT
# =====================================================================

def fit_ffd_power_law(energies, star_name, min_flares=MIN_FLARES_FOR_FFD):
    E = np.sort(np.asarray(energies, dtype=float))
    E = E[np.isfinite(E) & (E > 0)]
    if len(E) < min_flares:
        print(f"  Not enough flares with valid energies to fit a power law "
              f"for {star_name} (need >= {min_flares}, have {len(E)})")
        return np.nan, np.nan, E

    n_cumulative = np.arange(len(E), 0, -1)
    log_E = np.log10(E)
    log_N = np.log10(n_cumulative)
    slope, intercept = np.polyfit(log_E, log_N, 1)
    alpha = 1 - slope  # for a power-law FFD: N (>E) ~ E^(1-alpha)

    residuals = log_N - (slope * log_E + intercept)
    residual_std = np.std(residuals)
    slope_err = residual_std / (np.std(log_E) * np.sqrt(len(E)))
    alpha_err = slope_err

    plot_ffd(E, n_cumulative, slope, intercept, alpha, alpha_err, star_name)
    return alpha, alpha_err, E


def plot_ffd(E, n_cumulative, slope, intercept, alpha, alpha_err, star_name):
    plt.figure()
    plt.loglog(E, n_cumulative, "o", label="Observed flares")

    if np.isfinite(alpha):
        E_fit = np.logspace(np.log10(E.min()), np.log10(E.max()), 100)
        N_fit = 10 ** (slope * np.log10(E_fit) + intercept)
        plt.loglog(E_fit, N_fit, "r--", label=fr"fit: $\alpha$ = {alpha:.2f} $\pm$ {alpha_err:.2f}")

    plt.xlabel("Flare energy (erg)")
    plt.ylabel("Total number of flares $\\geq$ E")
    plt.title(f"{star_name}: flare frequency distribution")
    plt.legend()
    show_figure(f"{star_name.replace(' ', '')}_FFD")


# 8. PER-STAR STUFF
# =====================================================================

def run_pipeline_for_star(star_id, star_name, L_star, n_bootstrap, period_range=None, min_flares_for_ffd=MIN_FLARES_FOR_FFD):
    print(f"\n=== Processing {star_name} ({search_target_string(star_id)}) ===")
    min_period, max_period = period_range if period_range else (MIN_PERIOD_DAYS, MAX_PERIOD_DAYS)
    if period_range:
        print(f"  Using star-specific rotation search window: "
              f"{min_period:.1f}-{max_period:.1f} d")

    time_arr, flux, flux_rot, baseline_days, kept_sectors, resolved_tic_id = download_and_clean(
        star_id, star_name, max_period_days=max_period
    )

    # flares and energies use the short window flatten flux
    flare_catalog, median_flux, flare_mask = detect_flares(time_arr, flux)
    flare_catalog.to_csv(
        f"{OUTDIR}/{star_name.replace(' ', '')}_flare_catalog.csv", index=False)
    print(f"  Detected {len(flare_catalog)} flare events")

    rate, rate_err = flare_rate_with_error(len(flare_catalog), baseline_days)
    print(f"  Flare rate: {rate:.4f} +/- {rate_err:.4f} events/day")

    # rotation search uses the wide window flatten flux_rot
    nonflare_mask = build_rotation_exclusion_mask(
        time_arr, flux_rot, flare_mask, flare_catalog, kept_sectors
    )
    stitched_period, stitched_period_err = rotation_period_with_error(
        time_arr[nonflare_mask], flux_rot[nonflare_mask], star_name, n_bootstrap=n_bootstrap,
        min_period=min_period, max_period=max_period
    )
    print(f"  Rotation period (tentative, stitched-curve fit): "
          f"{stitched_period:.4f} +/- {stitched_period_err:.4f} days")

    resolution = check_rotation_alias(
        kept_sectors, star_name, stitched_period, time_arr, flux_rot, nonflare_mask, flare_catalog,
        min_period=min_period, max_period=max_period
    )
    period = resolution["period"]
    period_err = resolution.get("period_err", stitched_period_err)
    period_source = resolution["source"]
    confirmed = resolution["confirmed"]
    print(f"  Rotation period (final): {period:.4f} +/- {period_err:.4f} days "
          f"[source: {period_source}, confirmed: {confirmed}]")

    alpha, alpha_err = np.nan, np.nan
    if L_star is not None and len(flare_catalog) > 0:
        flare_catalog = estimate_flare_energies(flare_catalog, time_arr, flux,  median_flux, L_star)
        flare_catalog.to_csv(
            f"{OUTDIR}/{star_name.replace(' ', '')}_flare_events_with_energy.csv",
            index=False)
        alpha, alpha_err, _ = fit_ffd_power_law(flare_catalog["energy_erg"], star_name, min_flares=min_flares_for_ffd)
        if np.isfinite(alpha):
            print(f"  FFD power-law index alpha: {alpha:.3f} +/- {alpha_err:.3f}")
    elif L_star is None:
        print(f"  No L_star given for {star_name}; skipping flare energy calculation")

    return {
        "tic_id": resolved_tic_id if resolved_tic_id is not None else star_id,
        "star_name": star_name,
        "baseline_days": baseline_days,
        "n_flares": len(flare_catalog),
        "flare_rate_per_day": rate,
        "flare_rate_err": rate_err,
        "rotation_period_days": period,
        "rotation_period_err": period_err,
        "rotation_period_source": period_source,
        "rotation_period_confirmed": confirmed,
        "ffd_alpha": alpha,
        "ffd_alpha_err": alpha_err,
    }

# 9. RUN FULL SAMPLE
# =====================================================================

def main():
    parser = argparse.ArgumentParser(description="M-Dwarf Flare Analysis Pipeline (TESS)")
    parser.add_argument("--bootstrap", type=int, default=N_BOOTSTRAP, help=f"bootstrap resamples for rotation-period error bars "  f"(default: {N_BOOTSTRAP}), lower for a quicker rough estimate")
    args = parser.parse_args()

    results = []
    for star_id, info in STAR_CATALOG.items():
        try:
            result = run_pipeline_for_star(star_id, info["name"], info["L_star_erg_s"],
                                            args.bootstrap,
                                            period_range=info.get("period_range"),
                                            min_flares_for_ffd=info.get(
                                                "min_flares_for_ffd", MIN_FLARES_FOR_FFD))
            results.append(result)
        except Exception as e:
            print(f"failed for {search_target_string(star_id)} ({info['name']}): {e}")

    if not results:
        print("No stars processed sad face")
        return

    summary = pd.DataFrame(results)
    summary.to_csv(f"{OUTDIR}/sample_summary.csv", index=False)
    print("\n=== SAMPLE SUMMARY ===")
    print(summary)

    if len(summary) > 1:
        plt.figure()
        # confirmed and unconfirmed get different markers cause its nice
        confirmed = summary["rotation_period_confirmed"].astype(bool)
        for mask, label, fmt in [(confirmed, "Confirmed", "o"), (~confirmed, "Unconfirmed", "o")]:
            if mask.any():
                plt.errorbar(summary.loc[mask, "rotation_period_days"],
                              summary.loc[mask, "flare_rate_per_day"],
                              xerr=summary.loc[mask, "rotation_period_err"],
                              yerr=summary.loc[mask, "flare_rate_err"],
                              fmt=fmt, label=label)
        plt.legend()
        for _, row in summary.iterrows():
            plt.annotate(row["star_name"], (row["rotation_period_days"], row["flare_rate_per_day"]))
        plt.xlabel("Rotation period (days)")
        plt.ylabel("Flare rate (events/day)")
        plt.title("Flare Rate vs. Rotation Period Across Sample")
        show_figure("sample_rotation_vs_flarerate")


if __name__ == "__main__":
    main()
#yay!!!!!
