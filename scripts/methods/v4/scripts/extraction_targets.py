"""Resolve registered analytical channels for a reaction or its method-matched blanks."""
import math

from candidate_comparison import registered_masses, matches_channel, registration_applies


BLANK_ROLES = {"blank", "substrate_blank", "reagent_blank"}


def analytical_targets(batch, sample):
    contexts = [sample]
    method = sample.get("method_id") or ""
    if sample.get("role") in BLANK_ROLES and method and not method.startswith("unverified:"):
        contexts.extend(s for s in batch.get("samples", []) if s.get("role", "reaction") == "reaction"
                        and s.get("method_id") == method and sample.get("reaction_id") in (None, "", s.get("reaction_id")))
    found = {}
    for current in contexts:
        reaction_id = current.get("reaction_id")
        explicit = [target for target in batch.get("targets", []) if registration_applies(target, current)]
        reaction = batch.get("reactions", {}).get(reaction_id, {})
        product = reaction.get("product") or {}
        if registration_applies(product, current):
            registration = {**batch, "targets": [t for t in explicit if "product_mz" not in t]}
            for target_id, by_sign in registered_masses(registration, current).items():
                for sign, masses in by_sign.items():
                    for mass in masses:
                        found[str(target_id), sign, mass, 0] = {"target_id": str(target_id), "polarity": sign, "mz": mass}
        for kind in ("product", "internal_standard"):
            compound = reaction.get(kind)
            if registration_applies(compound, current):
                explicit.append({**compound, "role": kind})
                if kind == "internal_standard":
                    for sign, label in (("+", "mz_positive"), ("-", "mz_negative")):
                        if compound.get(label) is not None:
                            explicit.append({**compound, "role": kind, "polarity": sign, "theoretical_mz": compound[label]})
        for target in explicit:
            role = target.get("role")
            sign = target.get("polarity")
            if role not in (None, "product", "candidate_product", "internal_standard") or sign not in ("+", "-"):
                continue
            target_id = str(target.get("target_id") or target.get("compound_id") or
                            ("internal_standard" if role == "internal_standard" else reaction_id or "registered_ion"))
            if "product_mz" in target or "precursor_mz" in target:
                q1, q3 = target.get("precursor_mz"), target.get("product_mz")
                if all(type(v) in (int, float) and math.isfinite(v) and v > 0 for v in (q1, q3)):
                    found[target_id, sign, q1, q3] = dict(target_id=target_id, polarity=sign, precursor_mz=q1, product_mz=q3)
            else:
                mass = target.get("theoretical_mz", target.get("nominal_mz"))
                if type(mass) in (int, float) and math.isfinite(mass) and mass > 0:
                    found[target_id, sign, mass, 0] = dict(target_id=target_id, polarity=sign, mz=mass)
    return [found[key] for key in sorted(found)]


def matching_targets(meta, targets):
    if meta.get("detector") != "MS" or meta.get("polarity") not in ("+", "-"):
        return []
    same_sign = [t for t in targets if t["polarity"] == meta["polarity"]]
    if meta.get("acquisition_type") == "MRM":
        from targeted_channels import matches_transition
        return [t for t in same_sign if "product_mz" in t and matches_transition(meta, t)]
    return [t for t in same_sign if "mz" in t and matches_channel(meta, t["mz"])]
