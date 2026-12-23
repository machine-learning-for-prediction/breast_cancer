def clinical(cohort):
    sample = readtab(
        profile(cohort, "data_clinical_sample.txt"),
        comment="#", dtype=str,
    )

    patient = readtab(
        profile(cohort, "data_clinical_patient.txt"),
        comment="#", dtype=str,
    )

    for table in (sample, patient):
        table.columns = [str(c).strip() for c in table.columns]

    for table, key in [
        (sample, "SAMPLE_ID"),
        (patient, "PATIENT_ID"),
    ]:
        if key not in table.columns:
            raise ValueError(f"{cohort}: missing clinical key {key}")

        table[key] = clean(table[key])

        if table[key].isna().any() or table[key].duplicated().any():
            raise ValueError(
                f"{cohort}: missing or duplicate {key}"
            )

    if "PATIENT_ID" not in sample.columns:
        raise ValueError(
            f"{cohort}: sample-to-patient mapping unavailable"
        )

    sample["PATIENT_ID"] = clean(sample["PATIENT_ID"])

    shared = (
        set(sample.columns) & set(patient.columns)
    ) - {"PATIENT_ID"}

    sample = sample.rename(
        columns={c: c + "_SAMPLE" for c in shared}
    )

    return sample.merge(
        patient,
        on="PATIENT_ID",
        how="left",
        validate="many_to_one",
    ).set_index("SAMPLE_ID")


def field(table, names, cohort, label):
    """Exact aliases only; never return an arbitrary first column."""
    aliases = [
        alias
        for name in names
        for alias in (name, name + "_SAMPLE")
    ]

    for name in aliases:
        if name in table.columns:
            values = clean(table[name])

            if values.notna().any():
                AUDIT.append({
                    "cohort": cohort,
                    "field": label,
                    "source": name,
                    "nonmissing": int(values.notna().sum()),
                    "values": (
                        values.value_counts().to_dict()
                        if values.nunique() <= 30
                        else "continuous/many values"
                    ),
                })
                return values

    AUDIT.append({
        "cohort": cohort,
        "field": label,
        "source": "unavailable",
        "nonmissing": 0,
    })

    return pd.Series(
        pd.NA, index=table.index, dtype="string"
    )


def load_cohort(cohort, abundance_file, cna_file, discrete):
    cna = matrix(
        profile(cohort, cna_file),
        discrete=discrete,
    )

    abundance = matrix(
        profile(cohort, abundance_file),
        known_symbols=cna.index,
    )

    genes = abundance.index.intersection(cna.index)
    overlap_fraction = len(genes) / max(len(abundance), 1)

    AUDIT.append({
        "cohort": cohort,
        "abundance_genes": len(abundance),
        "CNA_genes": len(cna),
        "matched_genes": len(genes),
        "fraction_abundance_identifiers_matching_CNA_symbols": (
            overlap_fraction
        ),
        "unmatched_identifier_examples": (
            abundance.index.difference(cna.index)[:12].tolist()
        ),
    })

    if not len(genes):
        raise ValueError(
            f"{cohort}: no gene-identifier overlap. "
            "Inspect identifier examples in the audit."
        )


    if cohort == "P" and overlap_fraction < 0.50:
        raise ValueError(
            "CPTAC protein identifiers match fewer than 50% of CNA "
            "gene symbols. Inspect the identifier examples in "
            "field_and_sample_audit.json. Explicit accession mapping "
            "may be required; identifiers will not be guessed."
        )

    cl = clinical(cohort)

    ids = sorted(
        set(abundance.columns)
        & set(cna.columns)
        & set(cl.index)
    )

    cl = cl.loc[ids].dropna(subset=["PATIENT_ID"])
    before = len(cl)

    # Deterministic selection, not expression- or outcome-based selection.
    cl = cl.loc[~cl.PATIENT_ID.duplicated()].copy()

    if cl.empty:
        raise ValueError(f"No paired patients in {cohort}")

    type_columns = [
        c for c in cl.columns
        if "SAMPLE_TYPE" in c.upper()
        or "SPECIMEN_TYPE" in c.upper()
    ]

    cl[["PATIENT_ID", *type_columns]].reset_index().to_csv(
        LOCAL / f"{cohort}_sample_map_DO_NOT_UPLOAD.csv",
        index=False,
    )

    AUDIT.append({
        "cohort": cohort,
        "abundance_profile": abundance_file,
        "CNA_profile": cna_file,
        "paired_samples_before_patient_deduplication": before,
        "paired_patients": len(cl),
        "matched_genes": len(genes),
        "sample_type_columns": type_columns,
        "sample_type_counts": {
            c: cl[c].value_counts(dropna=False).to_dict()
            for c in type_columns
        },
        "sample_policy": (
            "First lexicographically ordered matched sample per patient. "
        ),
    })

    print(
        f"{cohort}: {len(genes)} genes; "
        f"{len(cl)} matched patients",
        flush=True,
    )

    return (
        abundance.loc[genes, cl.index],
        cna.loc[genes, cl.index],
        cl,
    )