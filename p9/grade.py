"""Pre-registered grading rules (see PREREGISTRATION.md). Pure standard library.

Part of p9-candidate-des, MV2 / Munim, Inc. Apache-2.0.
Made with AI agents working in MV2's name.
"""

BIN_EDGES = [19.5 + 0.5 * k for k in range(12)]      # 19.5, 20.0, ..., 25.0

G1_MIN_DETECTIONS = 1000
G1_MIN_COVERED_FRAC = 0.5
G2_MAG_RANGE = (20.0, 22.0)
G2_MIN_RECOVERY = 0.8
G2_MIN_INJECTIONS = 20
G3_MAX_NULL_LINKS = 1


def recovery_curve(records, edges=BIN_EDGES, covered_only=False):
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = [r for r in records if lo <= r["mag"] < hi and (r["covered"] or not covered_only)]
        n = len(sel)
        k = sum(1 for r in sel if r["recovered"])
        rows.append(dict(lo=lo, hi=hi, n=n, k=k, frac=(k / n if n else None)))
    return rows


def limit_mag(curve, level):
    """Faintest bin edge such that every bin from the bright end up to it has
    recovery >= level. None if the brightest bin already fails."""
    lim = None
    for row in curve:
        if row["n"] == 0 or row["frac"] < level:
            break
        lim = row["hi"]
    return lim


def pooled_recovery(records, lo, hi, covered_only=True):
    sel = [r for r in records if lo <= r["mag"] < hi and (r["covered"] or not covered_only)]
    if not sel:
        return 0, None
    return len(sel), sum(1 for r in sel if r["recovered"]) / len(sel)


def grade(n_detections, general_records, corridor_records, real_links, null_links):
    covered_frac = (sum(1 for r in general_records if r["covered"]) / len(general_records)
                    if general_records else 0.0)
    g1 = n_detections >= G1_MIN_DETECTIONS and covered_frac >= G1_MIN_COVERED_FRAC
    n2, f2 = pooled_recovery(general_records, G2_MAG_RANGE[0], G2_MAG_RANGE[1])
    g2 = n2 >= G2_MIN_INJECTIONS and f2 is not None and f2 >= G2_MIN_RECOVERY
    g3 = len(null_links) <= G3_MAX_NULL_LINKS

    if not g1:
        verdict = "INCONCLUSIVE_NO_DATA"
    elif real_links:
        verdict = "CANDIDATE_TRACK_FOUND"
    elif not g3:
        verdict = "INCONCLUSIVE_FALSE_ALARMS"
    elif not g2:
        verdict = "INCONCLUSIVE_LOW_SENSITIVITY"
    else:
        verdict = "NOT_FOUND"

    gen_all = recovery_curve(general_records)
    gen_cov = recovery_curve(general_records, covered_only=True)
    cor_all = recovery_curve(corridor_records) if corridor_records else []
    limits = dict(
        general_m50=limit_mag(gen_all, 0.5), general_m90=limit_mag(gen_all, 0.9),
        general_covered_m50=limit_mag(gen_cov, 0.5), general_covered_m90=limit_mag(gen_cov, 0.9),
        corridor_m50=limit_mag(cor_all, 0.5) if cor_all else None,
        corridor_m90=limit_mag(cor_all, 0.9) if cor_all else None,
    )
    return dict(
        verdict=verdict,
        gates=dict(
            G1_data=dict(passed=g1, n_detections=n_detections, general_covered_frac=covered_frac),
            G2_sensitivity=dict(passed=g2, n=n2, recovery=f2, mag_range=list(G2_MAG_RANGE)),
            G3_null=dict(passed=g3, null_links=len(null_links)),
        ),
        limits=limits,
        curves=dict(general_all=gen_all, general_covered=gen_cov, corridor_all=cor_all),
    )
