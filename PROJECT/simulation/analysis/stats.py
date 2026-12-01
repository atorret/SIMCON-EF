"""
Statistics of correlated MC time series (used by report/plots_project.ipynb).

block_error(x, nblocks) : error of the mean from nblocks contiguous block means.
block_curve(x)          : error vs block length (the plateau = the true error; Flyvbjerg & Petersen 1989).
drift_test(x)           : stationarity check. Split the series in 4 quarters; compare the spread of the
                          quarter means with the error of one quarter mean (20 blocks inside each quarter,
                          median over quarters). spread / sigma_q > DRIFT_Z -> not stationary.
                          False-alarm rate measured on 4000 stationary series (sigma_q is itself noisy,
                          so the normal-theory value is too optimistic): P(z > 6) = 2.5e-4 with 20 blocks
                          (1e-2 for z > 5 with 10 blocks, which is why those values were rejected).
"""
import numpy as np

DRIFT_Z = 6.0


def block_error(x, nblocks):
    x = np.asarray(x, float)
    if nblocks < 2:
        raise ValueError("need at least 2 blocks")
    m = len(x) // nblocks
    if m < 1:
        raise ValueError(f"{len(x)} samples cannot make {nblocks} blocks")
    b = x[:m * nblocks].reshape(nblocks, m).mean(1)
    return b.std(ddof=1) / np.sqrt(nblocks)


def block_curve(x, min_blocks=10):
    """Returns (block lengths, errors) for block lengths 1, 2, 4, ... with at least min_blocks blocks."""
    x = np.asarray(x, float)
    lens, errs = [], []
    m = 1
    while len(x) // m >= min_blocks:
        lens.append(m)
        errs.append(block_error(x, len(x) // m))
        m *= 2
    return np.array(lens), np.array(errs)


def drift_test(x, nblocks_per_quarter=20):
    """Returns (quarter means, spread, sigma_q, z)."""
    x = np.asarray(x, float)
    q = np.array_split(x[:len(x) // 4 * 4], 4)
    means = np.array([qq.mean() for qq in q])
    sig = float(np.median([block_error(qq, nblocks_per_quarter) for qq in q]))
    spread = float(means.max() - means.min())
    return means, spread, sig, spread / sig


if __name__ == '__main__':
    # Check against an AR(1) process x_t = a x_{t-1} + noise, whose exact error of the mean is known:
    # var(x) = 1/(1-a^2), integrated autocorrelation time tau = (1+a)/(1-a)  ->  err = sqrt(var * tau / n).
    rng = np.random.default_rng(1)
    a, n = 0.9, 400_000
    e = rng.normal(size=n)
    x = np.empty(n)
    x[0] = e[0] / np.sqrt(1 - a * a)
    for t in range(1, n):
        x[t] = a * x[t - 1] + e[t]
    exact = np.sqrt(1 / (1 - a * a) * (1 + a) / (1 - a) / n)
    lens, errs = block_curve(x)
    plateau = errs[(lens >= 256) & (lens <= 4096)].mean()
    print(f"AR(1) a={a}: exact err {exact:.5f}, block plateau {plateau:.5f}, naive {x.std() / np.sqrt(n):.5f}")
    assert abs(plateau / exact - 1) < 0.1, "block plateau does not reproduce the exact error"
    # drift test: stationary series must pass, a series with a step must fail
    zs = np.array([drift_test(rng.normal(size=20_000))[3] for _ in range(2000)])
    print(f"stationary noise: false alarms {(zs > DRIFT_Z).mean():.4f} over 2000 series (threshold z > {DRIFT_Z})")
    assert (zs > DRIFT_Z).mean() < 2e-3
    step = rng.normal(size=40_000)
    step[10_000:] += 0.1
    print(f"step of 0.1 (10 x the quarter error): z = {drift_test(step)[3]:.1f}")
    assert drift_test(step)[3] > DRIFT_Z
    print("stats.py checks passed")
