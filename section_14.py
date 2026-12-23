def make_figures(evidence, flow, protein_counts, survival):
    fig, ax = plt.subplots(figsize=(7, 4))

    labels = [
        "Replicated", "Eligible", "Stable", "Protein+", "Tier A"
    ]
    keys = [
        "replicated", "eligible", "stable",
        "protein_supported", "tier_A",
    ]

    ax.bar(labels, [flow[k] for k in keys])
    ax.set_ylabel("Genes")
    fig.tight_layout()
    fig.savefig(OUT / "Figure1_evidence_flow.jpg")
    plt.close(fig)

    eligible = evidence.loc[evidence.eligible]

    if len(eligible):
        fig, ax = plt.subplots(figsize=(6, 4))

        ax.scatter(
            eligible[["T_rho", "M_rho"]].min(axis=1),
            eligible.boot_freq,
            s=10,
        )

        ax.axhline(.70, ls="--", color="grey")
        ax.set_xlabel("Minimum cohort CNA–RNA Spearman rho")
        ax.set_ylabel("Conditional effect-rule selection frequency")
        fig.tight_layout()
        fig.savefig(OUT / "Figure2_conditional_stability.jpg")
        plt.close(fig)

    if len(protein_counts):
        fig, ax = plt.subplots(figsize=(8, 4))
        protein_counts.plot.barh(ax=ax)
        ax.set_xlabel("Bootstrap-stable genes")
        fig.tight_layout()
        fig.savefig(OUT / "Figure3_protein_coverage.jpg")
        plt.close(fig)

    estimable = survival.loc[
        survival.penalty.eq(0)
        & survival.state.eq("ok")
    ].sort_values("gene")

    if len(estimable):
        fig, ax = plt.subplots(
            figsize=(7, max(4, .22 * len(estimable)))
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
            "Internal overall survival: HR per SD (95% CI)"
        )
        fig.tight_layout()
        fig.savefig(OUT / "Figure4A_internal_survival.jpg")
        plt.close(fig)