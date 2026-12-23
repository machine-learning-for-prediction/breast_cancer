def local_test(
    gene, candidate_cna, comparator_cna, expression,
    comparator_name, peer_count,
):
    complete = (
        np.isfinite(candidate_cna)
        & np.isfinite(comparator_cna)
        & np.isfinite(expression)
    )

    a = candidate_cna[complete]
    b = comparator_cna[complete]
    y = expression[complete]

    row = {
        "gene": gene,
        "comparator": comparator_name,
        "peers": peer_count,
        "n": len(a),
        "discordant": int((a != b).sum()),
        "residual_CNA_fraction": np.nan,
        "residual_rho": np.nan,
        "state": "not_estimable",
        "reason": "",
    }

    if len(a) < 50:
        row["reason"] = "fewer_than_50_pairs"
        return row

    if min(np.ptp(a), np.ptp(b), np.ptp(y)) == 0:
        row["reason"] = "constant_measurement"
        return row

    design = np.column_stack([
        np.ones(len(b)), rankdata(b)
    ])

    residual_a = rank_residual(a, design)
    residual_y = rank_residual(y, design)

    fraction = np.var(residual_a) / np.var(rankdata(a))
    row["residual_CNA_fraction"] = float(fraction)

    if row["discordant"] < 10:
        row["reason"] = "fewer_than_10_discordant"
    elif fraction < .05:
        row["reason"] = "residual_CNA_fraction_below_0.05"
    elif np.std(residual_y) < 1e-7:
        row["reason"] = "negligible_residual_RNA_variance"
    else:
        row.update({
            "state": "estimable",
            "reason": "",
            "residual_rho": float(
                np.corrcoef(residual_a, residual_y)[0, 1]
            ),
        })

    return row


def locus_analysis(genes, abundance, cna, bands, cohort):
    mapped_bands = bands.reindex(cna.index)
    valid = mapped_bands.dropna()
    groups = valid.groupby(valid).groups

    neighbors = {
        "GRB7": ["ERBB2"],
        "ERBB2": ["GRB7"],
        "TAF2": ["DSCC1", "MYC"],
        "DSCC1": ["TAF2"],
        "MYC": ["TAF2"],
    }

    rows = []

    for gene in genes:
        band = mapped_bands.get(gene)

        peers = (
            [g for g in groups.get(band, []) if g != gene]
            if pd.notna(band) else []
        )

        a = cna.loc[gene].to_numpy()
        y = abundance.loc[gene].to_numpy()

        if len(peers) >= 2:
            peer_data = cna.loc[peers]
            required = max(2, int(np.ceil(len(peers) / 2)))

            comparator = peer_data.median(axis=0).where(
                peer_data.notna().sum(axis=0).ge(required)
            ).to_numpy()

            rows.append(local_test(
                gene, a, comparator, y,
                "other_same_band_median", len(peers),
            ))

        else:
            rows.append({
                "gene": gene,
                "comparator": "other_same_band_median",
                "peers": len(peers),
                "state": "not_estimable",
                "reason": "insufficient_peers_or_annotation",
            })

        for neighbor in neighbors.get(gene, []):
            if neighbor in cna.index:
                rows.append(local_test(
                    gene, a, cna.loc[neighbor].to_numpy(),
                    y, neighbor, 1,
                ))
            else:
                rows.append({
                    "gene": gene,
                    "comparator": neighbor,
                    "state": "not_estimable",
                    "reason": "comparator_missing",
                })

    for row in rows:
        row["cohort"] = cohort

    return rows