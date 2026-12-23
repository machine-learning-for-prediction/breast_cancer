def main():
    print(f"Run directory: {ROOT.resolve()}", flush=True)

    dump("environment.json", {
        "python": sys.version,
        "platform": platform.platform(),
        "seed": SEED,
        "bootstraps": BOOTSTRAPS,
        "packages": {
            p: version(p) for p in PACKAGES.values()
        },
    })

    script_name = globals().get("__file__")

    if script_name and Path(script_name).is_file():
        script_path = Path(script_name).resolve()
        track(script_path)
        AUDIT.append({
            "code_hash_status": "recorded",
            "file": str(script_path),
        })
    else:
        AUDIT.append({
            "code_hash_status": "not recorded",
            "reason": (
                "Notebook execution or no existing script path. "
            ),
        })


    # Download every input


    for study in STUDIES.values():
        archive = download(
            f"https://datahub.assets.cbioportal.org/{study}.tar.gz",
            DATA / f"{study}.tar.gz",
        )
        extract_archive(archive)

    download(
        "https://storage.googleapis.com/adult-gtex/"
        "bulk-gex/v10/rna-seq/" + GTEX_FILE,
        DATA / GTEX_FILE,
    )

    download(
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/"
        "GENE_INFO/Mammalia/" + GENE_INFO_FILE,
        DATA / GENE_INFO_FILE,
    )

    write_audits()


    # Validate all inputs before bootstrap


    print(
        "\nLoading and validating molecular inputs...",
        flush=True,
    )

    data = {
        cohort: load_cohort(
            cohort,
            RNA_FILES[cohort],
            "data_cna.txt",
            True,
        )
        for cohort in ["T", "M"]
    }

    protein_abundance, protein_cna, protein_clinical = load_cohort(
        "P",
        PROTEIN_FILE,
        "data_log2_cna.txt",
        False,
    )

    bands = annotation()
    normal = normal_reference()

    metabric_survival_frame = survival_frame(
        data["M"][2], "M"
    )

    # Check clinical coding before starting bootstrap.
    harmonize_survival(
        metabric_survival_frame,
        "METABRIC_preflight",
    )

    write_audits()

    # CNA–RNA screening

    tests = {}

    for cohort, (abundance, cna, _) in data.items():
        print(
            f"\nScreening {cohort} CNA–RNA associations...",
            flush=True,
        )

        tests[cohort] = screen(abundance, cna)

        gene_save(
            tests[cohort].assign(
                primary=primary(tests[cohort])
            ),
            cohort + "_screen",
            population="all paired cohort CNA/RNA genes",
        )

    common = tests["T"].index.intersection(tests["M"].index)
    tcga = tests["T"].loc[common]
    metabric = tests["M"].loc[common]

    evidence = tcga.add_prefix("T_").join(
        metabric.add_prefix("M_")
    )

    evidence["replicated"] = (
        primary(tcga) & primary(metabric)
    )
    evidence["tumor_score"] = tumor_score(tcga, metabric)

    replicated = evidence.index[evidence.replicated]

    print(
        "\nGenes passing primary rules in both cohorts: "
        f"{len(replicated)}",
        flush=True,
    )


    # Primary threshold sensitivity across all common genes

    sensitivity = []

    threshold_grid = {
        "freq": [.03, .05, .07],
        "rho": [.25, .30, .35],
        "delta": [.15, .20, .25],
        "q": [.01, .05, .10],
    }

    for parameter, levels in threshold_grid.items():
        for value in levels:
            selected = (
                primary(tcga, **{parameter: value})
                & primary(metabric, **{parameter: value})
            )

            union = int((selected | evidence.replicated).sum())
            intersection = int(
                (selected & evidence.replicated).sum()
            )

            sensitivity.append({
                "stage": "genome_wide_primary",
                "parameter": parameter,
                "value": str(value),
                "n": int(selected.sum()),
                "jaccard_with_primary": (
                    intersection / max(union, 1)
                ),
                "TAF2": bool(selected.get("TAF2", False)),
                "GRB7": bool(selected.get("GRB7", False)),
            })


    # Available covariate/subtype checks

    for cohort, (abundance, cna, cl) in data.items():
        subtype, covariates = available_covariates(cl, cohort)

        records = [
            robustness(
                cna.loc[g].to_numpy(),
                abundance.loc[g].to_numpy(),
                subtype,
                covariates,
            )
            for g in replicated
        ]

        checks = pd.DataFrame(
            records,
            index=replicated,
            columns=ROBUSTNESS_COLUMNS,
        )

        evidence = evidence.join(
            checks.add_prefix(cohort + "_")
        )

    evidence["eligible"] = (
        evidence.replicated
        & ~evidence.T_check.eq("fail")
        & ~evidence.M_check.eq("fail")
    )

    eligible = evidence.index[evidence.eligible]

    print(
        f"Genes eligible for conditional bootstrap: {len(eligible)}",
        flush=True,
    )

    gene_save(
        evidence,
        "checkpoint_prebootstrap_evidence",
        population=(
            "all common genes; primary and available-check results"
        ),
    )

    write_audits()


    # Protein analysis before bootstrap

    print(
        "\nAnalyzing CPTAC CNA–protein associations...",
        flush=True,
    )

    protein = protein_analysis(
        protein_abundance, protein_cna
    )

    gene_save(
        protein,
        "CPTAC_all",
        population="all paired CPTAC CNA/protein genes",
    )


    # Conditional bootstrap, with saved outputs

    stability, rank_correlations = bootstrap(
        eligible,
        data,
        evidence.loc[eligible, "tumor_score"],
    )

    gene_save(
        stability,
        "bootstrap_stability",
        population="eligible genes; conditional patient resampling",
    )

    save(
        rank_correlations,
        "conditional_rank_correlations",
        unit="bootstrap iteration",
        population=(
            "eligible genes; not genome-wide selection replication"
        ),
    )

    evidence = evidence.join(stability)

    evidence["stable"] = (
        evidence.eligible & evidence.boot_freq.ge(.70)
    )

    gene_save(
        evidence,
        "checkpoint_postbootstrap_evidence",
        population="all common genes with bootstrap results where evaluated",
    )

    write_audits()


    # Combine distinct evidence layers

    evidence = (
        evidence.join(protein)
        .join(normal)
        .join(bands)
    )

    evidence["protein_state"] = (
        evidence.protein_state.fillna("no_matched_profile")
    )

    evidence["low_reference_RNA"] = (
        evidence.critical_tpm.le(10)
        & evidence.any_tpm.le(25)
    )

    evidence["tier"] = np.select(
        [
            evidence.stable
            & evidence.protein_state.eq("pass")
            & evidence.low_reference_RNA,
            evidence.stable,
            evidence.eligible,
        ],
        ["A", "B", "C"],
        default="not_prioritized",
    )

    assert (~evidence.eligible | evidence.replicated).all()
    assert (~evidence.stable | evidence.eligible).all()

    assert evidence.loc[
        ~evidence.replicated, ["T_check", "M_check"]
    ].isna().all().all()


    # Stage-specific sensitivities

    for value in [.60, .70, .80]:
        sensitivity.append({
            "stage": "conditional_stability",
            "parameter": "boot_freq",
            "value": str(value),
            "n": int((
                evidence.eligible
                & evidence.boot_freq.ge(value)
            ).sum()),
        })

    for rho, q_value in [
        (.15, .10), (.20, .10), (.25, .10), (.20, .05)
    ]:
        sensitivity.append({
            "stage": "protein_among_stable",
            "parameter": "rho/q",
            "value": f"{rho}/{q_value}",
            "n": int((
                evidence.stable
                & evidence.protein_rho.ge(rho)
                & evidence.protein_q.le(q_value)
            ).sum()),
        })

    for critical, any_tissue in [(5, 15), (10, 25), (15, 35)]:
        sensitivity.append({
            "stage": "tier_A",
            "parameter": "critical/any_TPM",
            "value": f"{critical}/{any_tissue}",
            "n": int((
                evidence.stable
                & evidence.protein_state.eq("pass")
                & evidence.critical_tpm.le(critical)
                & evidence.any_tpm.le(any_tissue)
            ).sum()),
        })

    save(
        pd.DataFrame(sensitivity),
        "threshold_sensitivity",
        unit="threshold setting",
        population="stage-specific sensitivity populations",
    )

    gene_save(
        evidence,
        "all_evidence",
        population="all cross-cohort matched genes",
    )

    gene_save(
        evidence.reindex(list(dict.fromkeys(CONTROLS + FOCUS))),
        "controls_and_focus",
        population="named controls and focus genes",
    )

    gene_save(
        ranked_stable(evidence),
        "uncapped_stable_ranking",
        population="all stable genes; no cytoband cap",
    )


    # Display-cap sensitivity and frozen shortlist

    cap_rows = []

    for cap in [1, 2, 3, None]:
        selected = ranked_stable(evidence, cap, 50)

        for position, gene in enumerate(selected.index, start=1):
            cap_rows.append({
                "cap": "none" if cap is None else str(cap),
                "position": position,
                "gene": gene,
            })

    save(
        pd.DataFrame(
            cap_rows, columns=["cap", "position", "gene"]
        ),
        "cap_sensitivity_top50",
        unit="cap × display position",
        population="stable-gene display rankings",
    )

    shortlist = ranked_stable(evidence, 2, 50)
    genes = list(shortlist.index)

    gene_save(
        shortlist,
        "frozen_shortlist",
        population=(
            "up to 50 stable genes; two-per-cytoband display cap"
        ),
    )

    dump("frozen_shortlist.json", {
        "genes": genes,
        "rule": (
            "tier, bootstrap frequency, tumor score, gene symbol; cap=2"
        ),
        "survival_used_for_selection": False,
    })


    # Regional separability

    local_rows = []

    for cohort, (abundance, cna, _) in data.items():
        selected = replicated.union(
            pd.Index(FOCUS)
        ).intersection(abundance.index)

        local_rows.extend(locus_analysis(
            selected, abundance, cna, bands, cohort
        ))

    local_table = pd.DataFrame(
        local_rows, columns=LOCAL_COLUMNS
    )

    save(
        local_table,
        "local_CNA_separability",
        unit="gene × comparator × cohort",
        population="replicated genes and available focus genes",
    )

    save(
        local_table.loc[local_table.gene.isin(FOCUS)],
        "focus_CNA_separability",
        unit="gene × comparator × cohort",
        population="named focus genes",
    )


    # Assessment denominators

    joint_checks = (
        evidence.loc[evidence.replicated]
        .groupby(["T_check", "M_check"], dropna=False)
        .size()
        .reset_index(name="n")
    )

    save(
        joint_checks,
        "adjustment_denominators",
        unit="joint check category",
        population="replicated genes only",
    )

    for cohort in ["T", "M"]:
        detailed = (
            evidence.loc[evidence.replicated]
            .groupby(
                [
                    cohort + "_partial_state",
                    cohort + "_subtype_state",
                ],
                dropna=False,
            )
            .size()
            .reset_index(name="n")
        )

        save(
            detailed,
            cohort + "_adjustment_components",
            unit="check category",
            population="replicated genes only",
        )

    protein_counts = evidence.loc[
        evidence.stable, "protein_state"
    ].value_counts()

    save(
        protein_counts.rename_axis(
            "protein_state"
        ).reset_index(name="n"),
        "stable_protein_denominators",
        unit="protein assessment category",
        population="all stable genes",
    )

    write_audits()


    # Internal survival

    print(
        "\nFitting internal METABRIC survival models...",
        flush=True,
    )

    survival = cox_analysis(
        genes,
        data["M"][0],
        metabric_survival_frame,
        "METABRIC_internal",
    )

    primary_fits = survival.loc[survival.penalty.eq(0)]
    estimable = primary_fits.loc[primary_fits.state.eq("ok")]

    save(
        estimable.loc[estimable.q.lt(.05)].sort_values("q"),
        "internal_survival_BH05",
        unit="gene",
        population="estimable primary models with BH q<0.05",
    )

    cox_nonph_sensitivity(
        genes,
        data["M"][0],
        metabric_survival_frame,
        "METABRIC_internal",
        survival,
    )

    # Summary

    stable_evidence = evidence.loc[evidence.stable]

    evaluable_states = [
        "pass", "below_effect",
        "above_q", "below_effect_and_above_q",
    ]

    evaluable_protein = stable_evidence.protein_state.isin(
        evaluable_states
    )

    matched_protein = ~stable_evidence.protein_state.eq(
        "no_matched_profile"
    )

    valid_rank_correlations = pd.to_numeric(
        rank_correlations.rank_rho, errors="coerce"
    ).dropna()

    tcga_assessed = evidence.T_check.isin(["pass", "fail"])
    metabric_assessed = evidence.M_check.isin(["pass", "fail"])

    flow = {
        "T_primary": int(primary(tests["T"]).sum()),
        "M_primary": int(primary(tests["M"]).sum()),
        "common_genes": len(evidence),
        "replicated": len(replicated),

        "replicated_assessed_both_cohorts": int((
            evidence.replicated
            & tcga_assessed
            & metabric_assessed
        ).sum()),

        "replicated_assessed_one_cohort": int((
            evidence.replicated
            & (tcga_assessed ^ metabric_assessed)
        ).sum()),

        "replicated_assessed_neither_cohort": int((
            evidence.replicated
            & ~tcga_assessed
            & ~metabric_assessed
        ).sum()),

        "measured_check_failures": int((
            evidence.replicated
            & (
                evidence.T_check.eq("fail")
                | evidence.M_check.eq("fail")
            )
        ).sum()),

        "eligible": len(eligible),
        "stable": int(evidence.stable.sum()),
        "protein_matched_among_stable": int(matched_protein.sum()),
        "protein_evaluable_among_stable": int(evaluable_protein.sum()),
        "protein_supported": int(protein_counts.get("pass", 0)),
        "tier_A": int(evidence.tier.eq("A").sum()),
        "exclusive_tier_B": int(evidence.tier.eq("B").sum()),
        "shortlist": len(genes),
        "planned_survival_tests": len(genes),
        "estimable_survival_tests": len(estimable),

        "nominal_adverse": int((
            estimable.p.lt(.05) & estimable.hr.gt(1)
        ).sum()),

        "BH_adverse": int((
            estimable.q.lt(.05) & estimable.hr.gt(1)
        ).sum()),

        "conditional_median_rank_rho": (
            float(valid_rank_correlations.median())
            if len(valid_rank_correlations)
            else None
        ),
    }

    dump("flow.json", flow)

    make_figures(
        evidence, flow, protein_counts, survival
    )

    write_audits()

    dump("run_status.json", {
        "status": "completed",
        "completed_UTC": datetime.now(timezone.utc).isoformat(),
    })

    print("ANALYSIS COMPLETED")
    print(json.dumps(flow, indent=2))
    print(f"\nResults: {OUT.resolve()}")
