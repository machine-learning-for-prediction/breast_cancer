def clean(series):
    series = series.astype("string").str.strip()

    return series.mask(
        series.str.upper().isin(MISSING_STRINGS)
    )


def symbols(series):
    return (
        clean(series)
        .str.split("|", regex=False)
        .str[0]
        .str.strip()
        .str.upper()
    )


def number(series):
    return pd.to_numeric(series, errors="coerce").astype(float)


def resolve_identifiers(series, known_symbols=None, composite=False):
    raw = clean(series)
    ordinary = symbols(raw)

    if not composite or known_symbols is None:
        return ordinary, 0, 0

    known = set(str(g).upper() for g in known_symbols)
    resolved = []
    token_resolved = 0
    ambiguous = 0

    for raw_value, default_value in zip(raw, ordinary):
        if pd.isna(raw_value):
            resolved.append(pd.NA)
            continue

        full_value = str(raw_value).strip().upper()

        if full_value in known:
            resolved.append(full_value)
            continue

        tokens = {
            token.strip().upper()
            for token in re.split(r"[|;]", str(raw_value))
            if token.strip()
        }

        matches = tokens & known

        if len(matches) == 1:
            resolved.append(next(iter(matches)))
            token_resolved += 1

        elif len(matches) > 1:
            resolved.append(pd.NA)
            ambiguous += 1

        else:
            resolved.append(default_value)

    return (
        pd.Series(resolved, index=series.index, dtype="string"),
        token_resolved,
        ambiguous,
    )


def matrix(path, discrete=False, known_symbols=None):
    """
    Read a gene-by-sample matrix.

    Explicitly supports CPTAC 'Composite.Element.REF'.
    Does not use an arbitrary first-column fallback.
    """
    table = readtab(path, comment="#")
    table.columns = [str(c).strip() for c in table.columns]

    choices = [
        "Hugo_Symbol", "HUGO_SYMBOL",
        "Gene Symbol", "GENE_SYMBOL",
        "Symbol", "SYMBOL", "gene",
        "Composite.Element.REF",
        "COMPOSITE.ELEMENT.REF",
        "NAME", "Name",
    ]

    gene_column = next(
        (c for c in choices if c in table.columns),
        None,
    )

    if gene_column is None:
        raise ValueError(
            f"No supported gene-identifier column: {path}. "
            f"First columns: {table.columns[:12].tolist()}"
        )

    is_composite = gene_column.upper() == "COMPOSITE.ELEMENT.REF"

    genes, token_resolved, ambiguous = resolve_identifiers(
        table[gene_column],
        known_symbols=known_symbols,
        composite=is_composite,
    )

    examples = pd.DataFrame({
        "reported_identifier": table[gene_column],
        "processed_identifier": genes,
    }).head(12).to_dict(orient="records")

    AUDIT.append({
        "file": str(path),
        "gene_identifier_column": gene_column,
        "identifier_examples": examples,
        "composite_tokens_resolved_by_exact_CNA_symbol_match": (
            token_resolved
        ),
        "ambiguous_composite_identifiers_dropped": ambiguous,
        "identifier_processing": (
            "trim and uppercase; ordinary fields retain text before |; "
            "Composite.Element.REF additionally permits a unique exact "
            "CNA-symbol token match; no comprehensive HGNC conversion"
        ),
    })

    metadata_columns = [
        gene_column, "Entrez_Gene_Id", "ENTREZ_GENE_ID",
        "EntrezGeneId", "Locus ID", "Gene ID",
        "Cytoband", "Description", "DESCRIPTION",
    ]

    numeric = table.drop(
        columns=metadata_columns, errors="ignore"
    ).apply(pd.to_numeric, errors="coerce")

    numeric.columns = numeric.columns.astype(str).str.strip()

    if numeric.columns.duplicated().any():
        raise ValueError(f"Duplicate sample columns: {path}")

    numeric.index = genes
    numeric = numeric.loc[numeric.index.notna()]
    numeric = numeric.dropna(how="all", axis=1)
    numeric = numeric.dropna(how="all", axis=0)

    if numeric.empty:
        raise ValueError(
            f"Empty numeric matrix after parsing: {path}"
        )

    duplicate_rows_before = int(
        numeric.index.duplicated(keep=False).sum()
    )
    discordant_genes_dropped = 0

    if discrete:
        allowed = numeric.isna() | numeric.isin([-2, -1, 0, 1, 2])

        if not allowed.all().all():
            raise ValueError(
                f"Unexpected discrete CNA values: {path}"
            )

        duplicate = numeric.index.duplicated(keep=False)

        if duplicate.any():
            conflicting = (
                numeric.loc[duplicate]
                .groupby(level=0)
                .nunique()
                .gt(1)
                .any(axis=1)
            )

            bad_genes = conflicting.index[conflicting]
            discordant_genes_dropped = len(bad_genes)
            numeric = numeric.loc[
                ~numeric.index.isin(bad_genes)
            ]

    if numeric.index.has_duplicates:
        numeric = numeric.groupby(
            level=0, sort=False
        ).median()

    numeric = numeric.dropna(how="all").astype(float)

    AUDIT.append({
        "file": str(path),
        "duplicate_rows_before_aggregation": duplicate_rows_before,
        "discordant_CNA_duplicate_genes_dropped": (
            discordant_genes_dropped
        ),
        "genes": len(numeric),
        "sample_columns": len(numeric.columns),
    })

    return numeric