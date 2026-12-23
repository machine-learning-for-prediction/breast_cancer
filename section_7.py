def rank_residual(values, design):
    ranked = rankdata(values)
    coefficients = np.linalg.lstsq(
        design, ranked, rcond=None
    )[0]
    return ranked - design @ coefficients


def available_covariates(cl, cohort):
    subtype = field(
        cl,
        [
            "PAM50", "PAM50_SUBTYPE",
            "PAM50_AND_CLAUDIN_SUBTYPE", "CLAUDIN_SUBTYPE",
            "MOLECULAR_SUBTYPE", "SUBTYPE",
        ],
        cohort,
        "molecular subtype",
    )

    purity = number(field(
        cl,
        [
            "PURITY", "TUMOR_PURITY",
            "ABSOLUTE_PURITY", "TUMOR_PERCENTAGE",
        ],
        cohort,
        "purity or tumour-content estimate",
    ))

    design = pd.DataFrame(index=cl.index)

    if subtype.nunique() >= 2:
        design = pd.get_dummies(
            subtype, drop_first=True, dtype=float
        )
        design.loc[subtype.isna(), :] = np.nan

    if purity.nunique() >= 2:
        design["purity"] = purity

    return subtype, design


def robustness(x, y, subtype, covariates):
    base = np.isfinite(x) & np.isfinite(y)
    partial = np.nan
    adjusted_n = 0

    if covariates.shape[1]:
        z = covariates.to_numpy(dtype=float)
        complete = base & np.isfinite(z).all(axis=1)
        adjusted_n = int(complete.sum())

        if adjusted_n >= 50:
            design = z[complete]
            design = design[:, np.ptp(design, axis=0) > 0]

            if design.shape[1]:
                design = np.column_stack([
                    np.ones(adjusted_n), design
                ])

                rx = rank_residual(x[complete], design)
                ry = rank_residual(y[complete], design)

                if np.std(rx) > 1e-7 and np.std(ry) > 1e-7:
                    partial = float(np.corrcoef(rx, ry)[0, 1])

    subtype_rhos = {}

    for label in subtype.dropna().unique():
        mask = (
            base
            & subtype.eq(label).fillna(False).to_numpy(bool)
        )

        if mask.sum() >= 30:
            rho = correlation(x[mask], y[mask])[0]

            if np.isfinite(rho):
                subtype_rhos[str(label)] = float(rho)

    positive_fraction = (
        float(np.mean(
            np.asarray(list(subtype_rhos.values())) > 0
        ))
        if subtype_rhos else np.nan
    )

    partial_state = (
        "unavailable" if not np.isfinite(partial)
        else "pass" if partial >= .15
        else "fail"
    )

    subtype_state = (
        "unavailable" if not subtype_rhos
        else "pass" if positive_fraction >= 2 / 3
        else "fail"
    )

    states = [partial_state, subtype_state]

    if "fail" in states:
        overall = "fail"
    elif states == ["unavailable", "unavailable"]:
        overall = "unavailable"
    else:
        overall = "pass"

    return {
        "partial_rho": partial,
        "adjusted_n": adjusted_n,
        "partial_state": partial_state,
        "tested_subtypes": len(subtype_rhos),
        "positive_fraction": positive_fraction,
        "subtype_state": subtype_state,
        "subtype_rhos": json.dumps(subtype_rhos, sort_keys=True),
        "check": overall,
    }