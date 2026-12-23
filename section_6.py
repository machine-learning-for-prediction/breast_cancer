def bh(values):
    values = pd.to_numeric(values, errors="coerce")
    q = pd.Series(np.nan, index=values.index, dtype=float)
    valid = np.isfinite(values)

    if valid.any():
        q.loc[valid] = multipletests(
            values.loc[valid], method="fdr_bh"
        )[1]

    return q


def correlation(x, y):
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan, np.nan

    result = spearmanr(x, y)
    return float(result.statistic), float(result.pvalue)


def metrics(x, y):
    complete = np.isfinite(x) & np.isfinite(y)
    x, y = x[complete], y[complete]

    amplified = y[x == 2]
    neutral = y[x == 0]

    rho, p = (
        correlation(x, y)
        if len(x) >= 50
        else (np.nan, np.nan)
    )

    delta = group_p = difference = np.nan

    if (
        len(x) >= 50
        and len(amplified) >= 10
        and len(neutral) >= 20
    ):
        test = mannwhitneyu(
            amplified, neutral, alternative="two-sided"
        )

        delta = (
            2 * test.statistic
            / (len(amplified) * len(neutral))
            - 1
        )
        group_p = float(test.pvalue)
        difference = np.median(amplified) - np.median(neutral)

    return (
        len(x),
        len(amplified),
        len(neutral),
        len(amplified) / len(x) if len(x) else np.nan,
        rho, p, delta, group_p, difference,
    )


def primary(table, freq=.05, rho=.30, delta=.20, q=.05):
    return (
        table.n.ge(50)
        & table.amp.ge(10)
        & table.neutral.ge(20)
        & table.freq.ge(freq)
        & table.rho.ge(rho)
        & table.delta.ge(delta)
        & table.median_difference.gt(0)
        & table.q.le(q)
        & table.group_q.le(q)
    )


def screen(abundance, cna):
    table = pd.DataFrame(
        [
            metrics(x, y)
            for x, y in zip(
                cna.to_numpy(), abundance.to_numpy()
            )
        ],
        index=abundance.index,
        columns=METRIC_COLUMNS,
    )

    table["q"] = bh(table.p)
    table["group_q"] = bh(table.group_p)
    return table


def tumor_score(a, b):
    """Heuristic molecular score; missing effects are not set to zero."""
    return (
        .5 * np.minimum(a.rho, b.rho).clip(0, 1)
        + .5 * np.minimum(a.delta, b.delta).clip(0, 1)
    )
