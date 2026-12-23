def survival_frame(cl, cohort):
    frame = pd.DataFrame(index=cl.index)
    frame["patient"] = cl.PATIENT_ID

    frame["months"] = number(field(
        cl,
        ["OS_MONTHS", "OVERALL_SURVIVAL_MONTHS"],
        cohort,
        "OS months",
    ))

    raw_event = field(
        cl,
        ["OS_STATUS", "VITAL_STATUS", "OVERALL_SURVIVAL_STATUS"],
        cohort,
        "OS event",
    ).str.upper()

    event_map = {
        "1:DECEASED": 1, "0:LIVING": 0,
        "1": 1, "0": 0,
        "DECEASED": 1, "DEAD": 1,
        "LIVING": 0, "ALIVE": 0,
    }

    unknown = sorted(
        set(raw_event.dropna()) - set(event_map)
    )

    if unknown:
        raise ValueError(
            f"{cohort}: unknown event codes {unknown}. "
            "Review the source dictionary."
        )

    frame["event"] = number(raw_event.map(event_map))

    frame["age"] = number(field(
        cl,
        [
            "AGE_AT_DIAGNOSIS",
            "AGE_AT_INITIAL_PATHOLOGIC_DIAGNOSIS",
            "AGE",
        ],
        cohort,
        "age",
    ))

    frame["grade"] = field(
        cl,
        ["NEOPLASM_HISTOLOGIC_GRADE", "GRADE", "TUMOR_GRADE"],
        cohort,
        "grade",
    )

    frame["er"] = field(
        cl,
        ["ER_STATUS", "ER_STATUS_BY_IHC"],
        cohort,
        "ER status",
    )

    return frame


def harmonize_survival(frame, cohort):
    frame = frame.copy()

    mappings = {
        "grade": {
            "1": "1", "2": "2", "3": "3",
            "1.0": "1", "2.0": "2", "3.0": "3",
            "I": "1", "II": "2", "III": "3",
            "GRADE 1": "1", "GRADE 2": "2", "GRADE 3": "3",
        },
        "er": {
            "POSITIVE": "positive", "NEGATIVE": "negative",
            "POS": "positive", "NEG": "negative",
            "POSITIVE (+)": "positive",
            "NEGATIVE (-)": "negative",
        },
    }

    for name, mapping in mappings.items():
        original = clean(frame[name]).str.upper()
        frame[name] = original.map(mapping)

        AUDIT.append({
            "cohort": cohort,
            "harmonized_field": name,
            "unmapped_codes": sorted(
                set(original.dropna()) - set(mapping)
            ),
            "before": original.value_counts().to_dict(),
            "after": frame[name].value_counts().to_dict(),
        })

    for name in ["months", "event", "age"]:
        frame[name] = number(frame[name])

    if not frame.event.dropna().isin([0, 1]).all():
        raise ValueError("Survival event must be coded 0/1.")

    AUDIT.append({
        "cohort": cohort,
        "survival_frame_rows": len(frame),
        "survival_nonmissing": frame.notna().sum().to_dict(),
    })

    return frame