def protein_analysis(abundance, cna):
    rows = []

    for gene, x, y in zip(
        abundance.index,
        cna.to_numpy(),
        abundance.to_numpy(),
    ):
        complete = np.isfinite(x) & np.isfinite(y)
        n = int(complete.sum())

        rho, p = (
            correlation(x[complete], y[complete])
            if n >= 30 else (np.nan, np.nan)
        )

        rows.append((gene, n, rho, p))

    table = pd.DataFrame(
        rows,
        columns=[
            "gene", "protein_n", "protein_rho", "protein_p"
        ],
    ).set_index("gene")

    table["protein_q"] = bh(table.protein_p)

    def assessment(row):
        if row.protein_n < 30:
            return "too_few_pairs"

        if not np.isfinite(row.protein_rho):
            return "not_estimable"

        effect = row.protein_rho >= .20
        significance = row.protein_q <= .10

        if effect and significance:
            return "pass"
        if not effect and not significance:
            return "below_effect_and_above_q"
        if not effect:
            return "below_effect"
        return "above_q"

    table["protein_state"] = table.apply(assessment, axis=1)
    return table


def annotation():
    table = readtab(
        track(DATA / GENE_INFO_FILE), dtype=str
    )

    required = {
        "Symbol", "Synonyms", "map_location", "chromosome",
    }

    if not required.issubset(table.columns):
        raise ValueError(
            f"Unexpected NCBI gene_info schema: {list(table.columns)}"
        )

    symbol = symbols(table.Symbol)
    chromosome = clean(table.chromosome).replace("-", pd.NA)
    location = clean(table.map_location).replace("-", pd.NA)
    locus = chromosome + ":" + location

    # Same first-row rule as before for the current symbol.
    current = pd.DataFrame({
        "symbol": symbol,
        "band": locus,
    })
    current = current.loc[
        current.symbol.notna() & ~current.symbol.duplicated()
    ]

    current_symbols = set(current.symbol.astype(str))
    mapped = current.set_index("symbol").band
    mapped = mapped.loc[mapped.notna()]

    synonym_rows = []

    for raw, loc in zip(table.Synonyms, locus):
        if pd.isna(raw) or pd.isna(loc):
            continue

        for token in str(raw).split("|"):
            token = token.strip().upper()

            if (
                not token
                or token == "-"
                or token in MISSING_STRINGS
                or token in current_symbols
            ):
                continue

            synonym_rows.append((token, loc))

    ambiguous = 0
    synonym_bands = pd.Series(dtype="string")

    if synonym_rows:
        synonyms = pd.DataFrame(
            synonym_rows, columns=["symbol", "band"]
        )
        n_bands = synonyms.groupby("symbol").band.nunique()
        ambiguous = int(n_bands.gt(1).sum())
        unique = n_bands.index[n_bands.eq(1)]

        synonym_bands = (
            synonyms.loc[synonyms.symbol.isin(unique)]
            .drop_duplicates("symbol")
            .set_index("symbol")
            .band
        )

    bands = pd.concat([mapped, synonym_bands])
    bands = bands.loc[~bands.index.duplicated(keep="first")]
    bands.name = "band"

    AUDIT.append({
        "file": str(DATA / GENE_INFO_FILE),
        "annotation": "NCBI gene_info Symbol, else unique Synonyms",
        "current_symbol_bands": int(len(mapped)),
        "unique_synonym_bands": int(len(synonym_bands)),
        "ambiguous_synonyms_not_used": ambiguous,
    })

    return bands


def normal_reference():
    table = readtab(track(DATA / GTEX_FILE), skiprows=2)

    if not {"Name", "Description"}.issubset(table.columns):
        raise ValueError("Unexpected GTEx GCT schema")

    genes = symbols(table.Description)

    table = table.drop(
        columns=["Name", "Description"]
    ).apply(pd.to_numeric, errors="coerce")

    table.index = genes
    table = table.loc[
        table.index.notna()
    ].groupby(level=0).median()

    def normalize(text):
        return " ".join(
            str(text).lower()
            .replace("_", " ")
            .replace("-", " ")
            .split()
        )

    critical = [
        c for c in table.columns
        if any(
            pattern in normalize(c)
            for pattern in CRITICAL_TISSUE_PATTERNS
        )
    ]

    unmatched = [
        pattern for pattern in CRITICAL_TISSUE_PATTERNS
        if not any(pattern in normalize(c) for c in critical)
    ]

    if unmatched:
        raise ValueError(
            f"Unmatched GTEx tissue patterns: {unmatched}"
        )

    dump("GTEx_tissues.json", {
        "all": list(table.columns),
        "critical": critical,
        "all_count": len(table.columns),
        "critical_count": len(critical),
    })

    return pd.DataFrame({
        "critical_tpm": table[critical].max(
            axis=1, skipna=False
        ),
        "any_tpm": table.max(axis=1, skipna=False),
    })