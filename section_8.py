def bootstrap(genes, data, baseline):
    columns = [
        "boot_freq", "median_score", "score_p025", "score_p975",
        "median_rank", "rank_p025", "rank_p975",
        "top10_freq", "top25_freq", "top50_freq",
    ]

    if not len(genes):
        return (
            pd.DataFrame(index=genes, columns=columns, dtype=float),
            pd.DataFrame(columns=["iteration", "rank_rho"]),
        )

    arrays = {
        c: (
            abundance.loc[genes].to_numpy(),
            cna.loc[genes].to_numpy(),
        )
        for c, (abundance, cna, _) in data.items()
    }

    score_vectors = []
    rank_vectors = []
    pass_vectors = []
    correlation_rows = []

    for iteration in range(BOOTSTRAPS):
        rng = np.random.default_rng(SEED + iteration + 1)
        tables = {}
        accepted = []

        for cohort, (abundance, cna) in arrays.items():
            positions = rng.integers(
                0, cna.shape[1], size=cna.shape[1]
            )

            table = pd.DataFrame(
                [
                    metrics(x[positions], y[positions])
                    for x, y in zip(cna, abundance)
                ],
                index=genes,
                columns=METRIC_COLUMNS,
            )

            tables[cohort] = table

            # Conditional numerical rules only.
            # Genome-wide BH and covariate checks are NOT repeated.
            accepted.append(
                table.n.ge(50)
                & table.amp.ge(10)
                & table.neutral.ge(20)
                & table.freq.ge(.05)
                & table.rho.ge(.30)
                & table.delta.ge(.20)
                & table.median_difference.gt(0)
            )

        score = tumor_score(tables["T"], tables["M"])
        rank = score.rank(ascending=False, method="average")

        score_vectors.append(score)
        rank_vectors.append(rank)
        pass_vectors.append(accepted[0] & accepted[1])

        paired = pd.concat([baseline, score], axis=1).dropna()
        rank_rho = np.nan

        if len(paired) >= 3:
            rank_rho = correlation(
                paired.iloc[:, 0].to_numpy(),
                paired.iloc[:, 1].to_numpy(),
            )[0]

        correlation_rows.append({
            "iteration": iteration + 1,
            "rank_rho": rank_rho,
        })

        if (iteration + 1) % 25 == 0:
            print(
                f"Bootstrap {iteration + 1}/{BOOTSTRAPS}",
                flush=True,
            )

    scores = pd.DataFrame(score_vectors)
    ranks = pd.DataFrame(rank_vectors)
    passes = pd.DataFrame(pass_vectors)

    result = pd.DataFrame({
        "boot_freq": passes.mean(),
        "median_score": scores.median(),
        "score_p025": scores.quantile(.025),
        "score_p975": scores.quantile(.975),
        "median_rank": ranks.median(),
        "rank_p025": ranks.quantile(.025),
        "rank_p975": ranks.quantile(.975),
    })

    for k in (10, 25, 50):
        result[f"top{k}_freq"] = ranks.le(k).mean()

    return result, pd.DataFrame(
        correlation_rows,
        columns=["iteration", "rank_rho"],
    )