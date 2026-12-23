def dump(name, obj):
    (OUT / name).write_text(
        json.dumps(obj, indent=2, default=str),
        encoding="utf-8",
    )


def track(path):
    path = Path(path)

    if not path.is_file():
        raise FileNotFoundError(path)

    key = str(path)

    if key not in USED:
        digest = hashlib.sha256()

        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(2**20), b""):
                digest.update(chunk)

        USED[key] = digest.hexdigest()

    return path


def save(
    frame,
    name,
    unit="gene",
    population="see analysis definition",
):
    """Save a CSV, validate numeric round-trip, register its description."""
    frame = frame.copy()

    spreadsheet_errors = {
        "#", "#####", "#N/A", "#REF!", "#VALUE!", "#DIV/0!",
    }

    for column in frame.select_dtypes(
        include=["object", "string"]
    ).columns:
        values = frame[column].dropna().astype(str)

        if values.isin(spreadsheet_errors).any():
            raise ValueError(
                f"Spreadsheet error string in {name}/{column}"
            )

    path = OUT / f"{name}.csv"
    frame.to_csv(path, index=False, na_rep="NA")

    check = pd.read_csv(path)

    if len(check) != len(frame):
        raise ValueError(f"CSV row-count mismatch: {name}")

    if list(check.columns) != list(frame.columns):
        raise ValueError(f"CSV column mismatch: {name}")

    for column in frame.select_dtypes(include=[np.number]).columns:
        original = frame[column].to_numpy(dtype=float)
        exported = pd.to_numeric(
            check[column], errors="coerce"
        ).to_numpy(dtype=float)

        if not np.allclose(
            original, exported, equal_nan=True,
            rtol=1e-10, atol=1e-12,
        ):
            raise ValueError(
                f"Numeric export mismatch: {name}/{column}"
            )

    DATA_INDEX[:] = [
        item for item in DATA_INDEX
        if item["file"] != path.name
    ]

    DATA_INDEX.append({
        "file": path.name,
        "unit": unit,
        "population": population,
        "rows": len(frame),
        "columns": "; ".join(str(c) for c in frame.columns),
        "missing_code": "NA",
    })


def gene_save(frame, name, population):
    save(
        frame.rename_axis("gene").reset_index(),
        name,
        unit="gene",
        population=population,
    )


def write_audits():
    dump("field_and_sample_audit.json", AUDIT)
    dump("download_sources.json", SOURCES)
    dump("input_and_code_sha256.json", USED)

    pd.DataFrame(
        DATA_INDEX,
        columns=[
            "file", "unit", "population",
            "rows", "columns", "missing_code",
        ],
    ).to_csv(
        OUT / "Supplementary_Data_Index.csv",
        index=False,
    )