"""Quick structural probe of the SLIME formulation in a yeast-GEM SBML file.

Run: python unslimer/_inspect_model.py [path-to-sbml]
Prints the pieces the registry harvester must capture.
"""
import sys
import cobra

MODEL = sys.argv[1] if len(sys.argv) > 1 else r"C:/Work/GitHub/yeast-GEM/model/yeast-GEM.xml"


def rxn_str(rxn):
    def side(d):
        return " + ".join(f"{abs(c):.6g} {m.name} [{m.id}]" for m, c in d.items())
    react = {m: c for m, c in rxn.metabolites.items() if c < 0}
    prod = {m: c for m, c in rxn.metabolites.items() if c > 0}
    return f"{side(react)}  -->  {side(prod)}"


def main():
    print(f"loading {MODEL} ...")
    m = cobra.io.read_sbml_model(MODEL)
    print(f"model id={m.id}  mets={len(m.metabolites)}  rxns={len(m.reactions)}  genes={len(m.genes)}")

    slime = [r for r in m.reactions if "SLIME rxn" in (r.name or "")]
    print(f"\n# SLIME reactions: {len(slime)}")
    for r in slime[:6]:
        print(f"  {r.id} | {r.name}")
        print(f"      {rxn_str(r)}")

    chains = [met for met in m.metabolites if " chain [" in (met.name or "")]
    print(f"\n# acyl-chain pseudo-mets: {len(chains)}")
    for met in chains:
        print(f"  {met.id} | {met.name} | formula={met.formula}")

    backbones = [met for met in m.metabolites if "backbone" in (met.name or "")]
    print(f"\n# backbone pseudo-mets: {len(backbones)}")
    for met in backbones:
        print(f"  {met.id} | {met.name} | formula={met.formula} | comp={met.compartment}")

    print("\n# lipid pseudo-reactions (name contains 'lipid' and ('pseudoreaction' or 'backbone'/'chain'/'merge')):")
    for r in m.reactions:
        nm = (r.name or "").lower()
        if "lipid" in nm and ("pseudoreaction" in nm or "backbone" in nm or "chain" in nm or "merge" in nm or "tail" in nm):
            print(f"  {r.id} | {r.name}")
            print(f"      {rxn_str(r)}")

    print("\n# biomass pseudo-reaction(s):")
    for r in m.reactions:
        if "biomass" in (r.name or "").lower():
            print(f"  {r.id} | {r.name}")
            print(f"      {rxn_str(r)}")

    # what consumes/produces the generic 'lipid [cytoplasm]' (s_1096)?
    print("\n# reactions touching generic 'lipid [cytoplasm]':")
    for met in m.metabolites:
        if met.name == "lipid" or met.name == "lipid [cytoplasm]" or met.id == "s_1096":
            print(f"  met {met.id} | {met.name}")
            for r in met.reactions:
                print(f"     {r.id} | {r.name}: {rxn_str(r)}")


if __name__ == "__main__":
    main()
