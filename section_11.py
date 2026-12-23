def ranked_stable(table, cap=None, maximum=None):
    selected = table.loc[
        table.tier.isin(["A", "B"])
    ].copy()

    selected["symbol_order"] = selected.index.astype(str)

    selected = selected.sort_values(
        ["tier", "boot_freq", "tumor_score", "symbol_order"],
        ascending=[True, False, False, True],
    )

    fallback = pd.Series(
        "unknown:" + selected.index.astype(str),
        index=selected.index,
        dtype="string",
    )

    keys = selected.band.astype("string").fillna(fallback)

    if cap is not None:
        selected = selected.loc[
            selected.groupby(
                keys, sort=False
            ).cumcount().lt(cap)
        ]

    if maximum is not None:
        selected = selected.head(maximum)

    return selected.drop(columns="symbol_order")