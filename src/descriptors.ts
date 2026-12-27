/** Native keys are preserved here for interoperability with RDKit.js. */
export type RDKitDescriptors = Readonly<
  Record<
    | "exactmw"
    | "amw"
    | "lipinskiHBA"
    | "lipinskiHBD"
    | "NumRotatableBonds"
    | "NumHBD"
    | "NumHBA"
    | "NumHeavyAtoms"
    | "NumAtoms"
    | "NumHeteroatoms"
    | "NumAmideBonds"
    | "FractionCSP3"
    | "NumRings"
    | "NumAromaticRings"
    | "NumAliphaticRings"
    | "NumSaturatedRings"
    | "NumHeterocycles"
    | "NumAromaticHeterocycles"
    | "NumSaturatedHeterocycles"
    | "NumAliphaticHeterocycles"
    | "NumSpiroAtoms"
    | "NumBridgeheadAtoms"
    | "NumAtomStereoCenters"
    | "NumUnspecifiedAtomStereoCenters"
    | "labuteASA"
    | "tpsa"
    | "CrippenClogP"
    | "CrippenMR"
    | `chi${0 | 1 | 2 | 3 | 4}${"n" | "v"}`
    | "hallKierAlpha"
    | "kappa1"
    | "kappa2"
    | "kappa3"
    | "Phi",
    number
  >
>;

export function describe(raw: RDKitDescriptors) {
  return Object.freeze({
    molecularWeight: raw.amw,
    exactMass: raw.exactmw,
    logP: raw.CrippenClogP,
    molarRefractivity: raw.CrippenMR,
    tpsa: raw.tpsa,
    hydrogenBondDonors: raw.NumHBD,
    hydrogenBondAcceptors: raw.NumHBA,
    rotatableBonds: raw.NumRotatableBonds,
    heavyAtoms: raw.NumHeavyAtoms,
    totalAtoms: raw.NumAtoms,
    heteroatoms: raw.NumHeteroatoms,
    rings: raw.NumRings,
    aromaticRings: raw.NumAromaticRings,
    fractionCSP3: raw.FractionCSP3,
    stereocenters: raw.NumAtomStereoCenters,
    unspecifiedStereocenters: raw.NumUnspecifiedAtomStereoCenters,
  });
}

export type Descriptors = ReturnType<typeof describe>;
