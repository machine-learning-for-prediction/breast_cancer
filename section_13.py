def cox_analysis(genes, expression, frame, cohort):
    frame = harmonize_survival(frame, cohort)

    if frame.patient.isna().any():
        raise ValueError(f"{cohort}: missing patient identifiers")

    if frame.patient.duplicated().any():
        raise ValueError(f"{cohort}: expected one row per patient")

    rows = []
    diagnostics = []
    exclusions = []

    for gene in genes:
        values = (
            expression.loc[gene].reindex(frame.index)
            if gene in expression.index
            else pd.Series(np.nan, index=frame.index)
        )

        analysis = (
            frame.assign(expr=values)
            .drop(columns="patient")
            .replace([np.inf, -np.inf], np.nan)
        )

        complete = (
            analysis.notna().all(axis=1)
            & analysis.months.gt(0)
            & analysis.age.gt(0)
        )

        for included, mask in [
            (True, complete), (False, ~complete)
        ]:
            group = analysis.loc[mask]

            exclusions.append({
                "gene": gene,
                "cohort": cohort,
                "included": included,
                "n": len(group),
                "known_events": int(group.event.notna().sum()),
                "deaths": float(group.event.sum()),
                "median_age": group.age.median(),
                "grade_counts": json.dumps(
                    group.grade.value_counts().to_dict(),
                    sort_keys=True,
                ),
                "ER_counts": json.dumps(
                    group.er.value_counts().to_dict(),
                    sort_keys=True,
                ),
            })

        analysis = analysis.loc[complete].copy()
        reason = None
        model_data = None
        parameters = np.nan

        if gene not in expression.index:
            reason = "gene_missing"
        elif len(analysis) < 100:
            reason = "fewer_than_100_complete_cases"
        elif analysis.expr.nunique() < 2:
            reason = "constant_expression"
        elif (
            analysis.grade.nunique() < 2
            or analysis.er.nunique() < 2
        ):
            reason = "insufficient_covariate_variation"

        if reason is None:
            model_data = pd.get_dummies(
                analysis,
                columns=["grade", "er"],
                drop_first=True,
                dtype=float,
            )

            expression_sd = model_data.expr.std(ddof=1)

            if not np.isfinite(expression_sd) or expression_sd == 0:
                reason = "invalid_expression_SD"
            else:
                model_data["expr"] = (
                    model_data.expr - model_data.expr.mean()
                ) / expression_sd

                parameters = len(model_data.columns) - 2

                if analysis.event.sum() < max(20, 10 * parameters):
                    reason = "insufficient_deaths_for_model_size"

        for penalty in (0.0, 0.01, 0.10):
            row = {
                "gene": gene,
                "cohort": cohort,
                "penalty": penalty,
                "n": len(analysis),
                "events": int(analysis.event.sum()),
                "parameters": parameters,
                "state": reason or "fit_pending",
                "hr": np.nan,
                "lo": np.nan,
                "hi": np.nan,
                "p": np.nan,
                "q": np.nan,
                "expression_PH_p": np.nan,
                "error": "",
            }

            rows.append(row)

            if reason is not None:
                continue

            try:
                with warnings.catch_warnings():
                    warnings.simplefilter(
                        "error", ConvergenceWarning
                    )

                    model = CoxPHFitter(
                        penalizer=penalty,
                        l1_ratio=0.0,
                    )

                    model.fit(
                        model_data,
                        duration_col="months",
                        event_col="event",
                    )

                summary = model.summary.loc["expr"]

                row.update({
                    "state": "ok",
                    "hr": float(summary["exp(coef)"]),
                    "lo": float(summary["exp(coef) lower 95%"]),
                    "hi": float(summary["exp(coef) upper 95%"]),
                    "p": float(summary["p"]),
                })

                if penalty == 0:
                    try:
                        ph = proportional_hazard_test(
                            model,
                            model_data,
                            time_transform="rank",
                        ).summary

                        for term, result in ph.iterrows():
                            diagnostics.append({
                                "gene": gene,
                                "cohort": cohort,
                                "term": term,
                                "PH_p": float(result["p"]),
                            })

                        row["expression_PH_p"] = float(
                            ph.loc["expr", "p"]
                        )

                    except Exception as exc:
                        row["error"] = (
                            "PH diagnostic: " + str(exc)
                        )

            except Exception as exc:
                row.update({
                    "state": "fit_failed",
                    "error": str(exc),
                })

    result = pd.DataFrame(rows, columns=SURVIVAL_COLUMNS)
    primary_rows = result.penalty.eq(0)

    if primary_rows.any():
        p_values = result.loc[
            primary_rows, "p"
        ].astype(float)

        result.loc[primary_rows, "q"] = bh(
            p_values.fillna(1)
        ).where(p_values.notna())

    save(
        result,
        cohort + "_survival_all",
        unit="gene × penalty",
        population="entire frozen molecular display shortlist",
    )

    save(
        pd.DataFrame(
            diagnostics,
            columns=["gene", "cohort", "term", "PH_p"],
        ),
        cohort + "_PH_diagnostics",
        unit="gene × model term",
        population="estimable unpenalized models; descriptive diagnostics",
    )

    save(
        pd.DataFrame(
            exclusions,
            columns=[
                "gene", "cohort", "included", "n",
                "known_events", "deaths", "median_age",
                "grade_counts", "ER_counts",
            ],
        ),
        cohort + "_complete_case_comparison",
        unit="gene × inclusion group",
        population="all matched survival-frame patients",
    )

    return result


from lifelines import CoxPHFitter, CoxTimeVaryingFitter

AGE_EFFECT_SPLIT_MONTHS = 60.0
MIN_SIDE_EVENTS = 50

NONPH_COLUMNS = [
    "gene", "cohort", "n", "events", "events_early", "events_late",
    "parameters", "cut_months", "state",
    "hr", "lo", "hi", "p", "q", "error",
]


def _clinical_population(frame):
    clinical = frame.dropna(
        subset=["patient", "months", "event", "age", "grade", "er"]
    ).copy()
    clinical = clinical.loc[
        clinical.months.gt(0) & clinical.age.gt(0)
    ]
    if not clinical.event.isin([0, 1]).all():
        raise ValueError("Survival event must be coded 0/1.")
    return clinical


def _age_split(deaths, preferred):
    """Return (cut, rule). Fall back once to the median death time."""
    def sides(cut):
        early = int(deaths.le(cut).sum())
        late = int(deaths.gt(cut).sum())
        return early, late

    early, late = sides(preferred)
    if early >= MIN_SIDE_EVENTS and late >= MIN_SIDE_EVENTS:
        return float(preferred), "pre_specified_60_months"

    fallback = float(deaths.median())
    early, late = sides(fallback)
    if early >= MIN_SIDE_EVENTS and late >= MIN_SIDE_EVENTS:
        return fallback, "fallback_median_death_time"

    raise ValueError(
        "Age split is not identifiable: fewer than "
        f"{MIN_SIDE_EVENTS} deaths on one side of both "
        f"{preferred:g} months and the median death time."
    )


def _episodes(analysis, cut):
    age = analysis.age.to_numpy(dtype=float)
    months = analysis.months.to_numpy(dtype=float)
    event = analysis.event.to_numpy(dtype=float)

    early = analysis.copy()
    early["start"] = 0.0
    early["stop"] = np.minimum(months, cut)
    early["event_tv"] = np.where(months <= cut, event, 0.0)
    early["age_early"] = age
    early["age_late"] = 0.0

    late = analysis.loc[analysis.months.gt(cut)].copy()
    late["start"] = cut
    late["stop"] = late.months.to_numpy(dtype=float)
    late["event_tv"] = late.event.to_numpy(dtype=float)
    late["age_early"] = 0.0
    late["age_late"] = late.age.to_numpy(dtype=float)

    long = pd.concat([early, late], ignore_index=True)
    long = long.loc[long.stop.gt(long.start)].copy()
    return long[
        [
            "patient", "start", "stop", "event_tv",
            "expr", "age_early", "age_late", "er", "grade",
        ]
    ]


def cox_nonph_sensitivity(genes, expression, frame, cohort, primary):
    frame = harmonize_survival(frame, cohort + "_nonph_sensitivity")

    if frame.patient.isna().any() or frame.patient.duplicated().any():
        raise ValueError(f"{cohort}: survival frame is not one row per patient")

    clinical = _clinical_population(frame)
    deaths = clinical.loc[clinical.event.eq(1), "months"]
    cut, cut_rule = _age_split(deaths, AGE_EFFECT_SPLIT_MONTHS)

    early_deaths = int(deaths.le(cut).sum())
    late_deaths = int(deaths.gt(cut).sum())
    clinical_counts = (
        clinical.groupby(["er", "grade"], dropna=False)
        .agg(n=("event", "size"), events=("event", "sum"))
        .reset_index()
    )
    clinical_counts.insert(0, "cohort", cohort)
    occupied = clinical_counts.loc[clinical_counts.events.gt(0)]

    AUDIT.append({
        "cohort": cohort,
        "analysis": "nonph_sensitivity",
        "cut_months": cut,
        "cut_rule": cut_rule,
        "clinical_n": int(len(clinical)),
        "clinical_events": int(clinical.event.sum()),
        "events_at_or_before_cut": early_deaths,
        "events_after_cut": late_deaths,
        "strata_with_events": int(len(occupied)),
        "estimand": (
            "within-ER-and-grade expression HR per SD; "
            "piecewise-constant age effect"
        ),
    })

    rows = []
    ph_rows = []

    for gene in genes:
        values = (
            expression.loc[gene].reindex(frame.index)
            if gene in expression.index
            else pd.Series(np.nan, index=frame.index)
        )
        patient = frame[["patient"]].copy()
        patient["expr"] = values.to_numpy()
        analysis = clinical.join(patient[["expr"]], how="inner")
        analysis = analysis.loc[np.isfinite(analysis.expr)].copy()

        events_early = int(
            analysis.loc[analysis.months.le(cut), "event"].sum()
        )
        events_late = int(
            analysis.loc[analysis.months.gt(cut), "event"].sum()
        )
        parameters = 3  # expr, age_early, age_late
        reason = None

        if gene not in expression.index:
            reason = "gene_missing"
        elif len(analysis) < 100:
            reason = "fewer_than_100_complete_cases"
        elif analysis.expr.nunique() < 2:
            reason = "constant_expression"
        elif events_early < MIN_SIDE_EVENTS or events_late < MIN_SIDE_EVENTS:
            reason = "insufficient_deaths_on_one_side_of_split"
        elif analysis.event.sum() < max(20, 10 * parameters):
            reason = "insufficient_deaths_for_model_size"
        elif len(occupied) < 2:
            reason = "fewer_than_2_strata_with_events"

        row = {
            "gene": gene,
            "cohort": cohort,
            "n": int(len(analysis)),
            "events": int(analysis.event.sum()) if len(analysis) else 0,
            "events_early": events_early,
            "events_late": events_late,
            "parameters": parameters,
            "cut_months": cut,
            "state": reason or "fit_pending",
            "hr": np.nan,
            "lo": np.nan,
            "hi": np.nan,
            "p": np.nan,
            "q": np.nan,
            "error": "",
        }

        if reason is None:
            sd = analysis.expr.std(ddof=1)
            if not np.isfinite(sd) or sd == 0:
                row["state"] = "invalid_expression_SD"
            else:
                analysis["expr"] = (
                    analysis.expr - analysis.expr.mean()
                ) / sd
                # Same per-SD scaling as the original model.
                # Empty event strata do not contribute; drop them so
                # they are not entered as strata.
                keep = occupied[["er", "grade"]]
                analysis = analysis.merge(
                    keep, on=["er", "grade"], how="inner"
                )
                long = _episodes(analysis, cut)

                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("error", ConvergenceWarning)
                        model = CoxTimeVaryingFitter(penalizer=0.0)
                        model.fit(
                            long,
                            id_col="patient",
                            start_col="start",
                            stop_col="stop",
                            event_col="event_tv",
                            strata=["er", "grade"],
                            show_progress=False,
                        )
                    summary = model.summary.loc["expr"]
                    row.update({
                        "state": "ok",
                        "hr": float(summary["exp(coef)"]),
                        "lo": float(summary["exp(coef) lower 95%"]),
                        "hi": float(summary["exp(coef) upper 95%"]),
                        "p": float(summary["p"]),
                    })
                except Exception as exc:
                    row.update({
                        "state": "fit_failed",
                        "error": str(exc),
                    })

                try:
                    stratified = analysis[
                        ["months", "event", "expr", "age", "er", "grade"]
                    ].copy()
                    with warnings.catch_warnings():
                        warnings.simplefilter("error", ConvergenceWarning)
                        check = CoxPHFitter(penalizer=0.0)
                        check.fit(
                            stratified,
                            duration_col="months",
                            event_col="event",
                            strata=["er", "grade"],
                        )
                    ph = proportional_hazard_test(
                        check, stratified, time_transform="rank"
                    ).summary
                    for term, result in ph.iterrows():
                        ph_rows.append({
                            "gene": gene,
                            "cohort": cohort,
                            "term": term,
                            "PH_p": float(result["p"]),
                            "model": "stratified_ER_grade_linear_age",
                        })
                except Exception as exc:
                    ph_rows.append({
                        "gene": gene,
                        "cohort": cohort,
                        "term": "expr",
                        "PH_p": np.nan,
                        "model": "PH diagnostic failed: " + str(exc),
                    })

        rows.append(row)

    result = pd.DataFrame(rows, columns=NONPH_COLUMNS)
    p_values = result["p"].astype(float)
    result["q"] = bh(p_values.fillna(1)).where(p_values.notna())

    base = primary.loc[
        primary.penalty.eq(0),
        ["gene", "state", "hr", "lo", "hi", "p", "q"],
    ].rename(columns={
        "state": "orig_state",
        "hr": "orig_hr",
        "lo": "orig_lo",
        "hi": "orig_hi",
        "p": "orig_p",
        "q": "orig_q",
    })
    comparison = base.merge(result, on="gene", how="outer")
    comparison["orig_bh_adverse"] = (
        comparison.orig_q.lt(0.05) & comparison.orig_hr.gt(1)
    )
    comparison["sens_bh_adverse"] = (
        comparison.state.eq("ok")
        & comparison.q.lt(0.05)
        & comparison.hr.gt(1)
    )
    comparison["remains_bh_adverse"] = (
        comparison.orig_bh_adverse & comparison.sens_bh_adverse
    )

    save(
        result,
        cohort + "_survival_nonph_sensitivity",
        unit="gene",
        population=(
            "frozen shortlist; stratified by ER and grade; "
            "piecewise age effect; BH within this 50-test family"
        ),
    )
    save(
        comparison,
        cohort + "_survival_original_vs_nonph",
        unit="gene",
        population="original unpenalized Cox versus non-PH sensitivity",
    )
    save(
        clinical_counts,
        cohort + "_nonph_strata",
        unit="ER × grade stratum",
        population="clinical complete cases used to define the sensitivity",
    )
    save(
        pd.DataFrame(
            ph_rows,
            columns=["gene", "cohort", "term", "PH_p", "model"],
        ),
        cohort + "_nonph_stratified_PH_check",
        unit="gene × term",
        population=(
            "descriptive Schoenfeld check after ER/grade stratification; "
            "not used for model selection"
        ),
    )

    estimable = result.loc[result.state.eq("ok")].sort_values("gene")
    if len(estimable):
        fig, ax = plt.subplots(
            figsize=(7, max(4, 0.22 * len(estimable)))
        )
        ax.errorbar(
            estimable.hr,
            np.arange(len(estimable)),
            xerr=np.vstack([
                estimable.hr - estimable.lo,
                estimable.hi - estimable.hr,
            ]),
            fmt=".",
            color="black",
        )
        ax.set_yticks(np.arange(len(estimable)))
        ax.set_yticklabels(estimable.gene)
        ax.axvline(1, ls="--", color="grey")
        ax.set_xscale("log")
        ax.set_xlabel(
            "Sensitivity OS: HR per SD (95% CI)\n"
            "strata = ER, grade; age effect split at "
            f"{cut:g} months"
        )
        fig.tight_layout()
        fig.savefig(OUT / "Figure4b_nonph_sensitivity.jpg")
        plt.close(fig)

    dump(cohort + "_nonph_summary.json", {
        "cut_months": cut,
        "cut_rule": cut_rule,
        "events_at_or_before_cut": early_deaths,
        "events_after_cut": late_deaths,
        "planned_tests": int(len(result)),
        "estimable": int(result.state.eq("ok").sum()),
        "bh_adverse": sorted(
            comparison.loc[comparison.sens_bh_adverse, "gene"]
        ),
        "original_bh_adverse": sorted(
            comparison.loc[comparison.orig_bh_adverse, "gene"]
        ),
        "remain_bh_adverse": sorted(
            comparison.loc[comparison.remains_bh_adverse, "gene"]
        ),
        "lost_bh_adverse": sorted(
            comparison.loc[
                comparison.orig_bh_adverse & ~comparison.sens_bh_adverse,
                "gene",
            ]
        ),
        "gained_bh_adverse": sorted(
            comparison.loc[
                ~comparison.orig_bh_adverse & comparison.sens_bh_adverse,
                "gene",
            ]
        ),
    })
    return result, comparison