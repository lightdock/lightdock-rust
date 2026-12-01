//! Atomic solvation parameters of the PyDock scoring function, ported from LightDock
//! (`lightdock/scoring/cpydock/data/solvation.py`)

/// Desolvation energy per solvation type
const ASP_TYPE_ENERGIES: [f64; 11] = [
    0.0, 0.01918, 0.1108, -0.0391, -0.12604, -0.06256, -0.04255, -0.03128, -0.06877, 0.02576,
    0.00506,
];

/// Radius per solvation type
const ASP_TYPE_RADII: [f64; 11] = [0.0, 1.95, 1.8, 1.7, 1.7, 1.7, 1.6, 1.4, 1.4, 2.0, 1.85];

/// Solvation type of an atom in a given residue
fn asp_type(residue_name: &str, atom_name: &str) -> Option<usize> {
    let asp = match residue_name {
        "ABU" => match atom_name {
            "C" | "CA" | "CB" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "AHP" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CE" | "CG" | "CZ" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "AHX" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CE" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "ALA" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "APE" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "ARG" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CG" | "CZ" => 1,
            "N" | "NE" => 3,
            "NH1" | "NH2" => 5,
            "O" => 7,
            _ => return None,
        },
        "ASN" => match atom_name {
            "C" | "CA" | "CB" | "CG" => 1,
            "N" | "ND2" => 3,
            "O" | "OD1" => 7,
            _ => return None,
        },
        "ASP" => match atom_name {
            "C" | "CA" | "CB" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            "OD1" | "OD2" => 8,
            _ => return None,
        },
        "CYS" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "N" => 3,
            "O" => 7,
            "SG" => 9,
            _ => return None,
        },
        "GLN" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CG" => 1,
            "N" | "NE2" => 3,
            "O" | "OE1" => 7,
            _ => return None,
        },
        "GLU" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            "OE1" | "OE2" => 8,
            _ => return None,
        },
        "GLY" => match atom_name {
            "C" | "CA" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "HID" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD2" | "CE1" | "CG" => 2,
            "N" | "NE2" => 3,
            "ND1" => 4,
            "O" => 7,
            _ => return None,
        },
        "HIE" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD2" | "CE1" | "CG" => 2,
            "N" | "ND1" => 3,
            "NE2" => 4,
            "O" => 7,
            _ => return None,
        },
        "HIP" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD2" | "CE1" | "CG" => 2,
            "N" => 3,
            "ND1" | "NE2" => 4,
            "O" => 7,
            _ => return None,
        },
        "HIS" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD2" | "CE1" | "CG" => 2,
            "N" => 3,
            "ND1" | "NE2" => 4,
            "O" => 7,
            _ => return None,
        },
        "HSC" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD2" | "CE1" | "CG" => 2,
            "N" => 3,
            "ND1" | "NE2" => 4,
            "O" => 7,
            _ => return None,
        },
        "HSE" => match atom_name {
            "C" | "CA" | "CB" | "CG" => 1,
            "N" => 3,
            "O" | "OD" => 7,
            _ => return None,
        },
        "ILE" => match atom_name {
            "C" | "CA" | "CB" | "CD1" | "CG1" | "CG2" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "LEU" => match atom_name {
            "C" | "CA" | "CB" | "CD1" | "CD2" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "LYS" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CE" | "CG" => 1,
            "N" => 3,
            "NZ" => 4,
            "O" => 7,
            _ => return None,
        },
        "MET" => match atom_name {
            "C" | "CA" | "CB" | "CE" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            "SD" => 10,
            _ => return None,
        },
        "PCA" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            "OE1" => 8,
            _ => return None,
        },
        "PHE" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD1" | "CD2" | "CE1" | "CE2" | "CG" | "CZ" => 2,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "PRO" => match atom_name {
            "C" | "CA" | "CB" | "CD" | "CG" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        "SER" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "N" => 3,
            "OG" => 6,
            "O" => 7,
            _ => return None,
        },
        "THR" => match atom_name {
            "C" | "CA" | "CB" | "CG2" => 1,
            "N" => 3,
            "OG1" => 6,
            "O" => 7,
            _ => return None,
        },
        "TRP" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD1" | "CD2" | "CE2" | "CE3" | "CG" | "CH2" | "CZ2" | "CZ3" => 2,
            "N" | "NE1" => 3,
            "O" => 7,
            _ => return None,
        },
        "TYR" => match atom_name {
            "C" | "CA" | "CB" => 1,
            "CD1" | "CD2" | "CE1" | "CE2" | "CG" | "CZ" => 2,
            "N" => 3,
            "OH" => 6,
            "O" => 7,
            _ => return None,
        },
        "VAL" => match atom_name {
            "C" | "CA" | "CB" | "CG1" | "CG2" => 1,
            "N" => 3,
            "O" => 7,
            _ => return None,
        },
        _ => return None,
    };
    Some(asp)
}

/// Desolvation energy and radius of an atom depending on its AMBER type
fn amber_solvation(amber_type: &str) -> Option<(f64, f64)> {
    let values = match amber_type {
        "Br" | "C0" | "CU" | "Cl" | "Cs" | "F" | "FE" | "I" | "K" | "Li" | "MG" | "Na" | "P"
        | "Rb" | "Zn" => (0.0, 0.0),
        "C" | "CD" | "CT" | "CY" | "CZ" => (0.01918, 1.95),
        "C*" | "CA" | "CB" | "CC" | "CK" | "CM" | "CN" | "CQ" | "CR" | "CV" | "CW" => (0.1108, 1.8),
        "N" | "N*" | "N2" | "NA" | "NB" | "NC" | "NT" | "NY" => (-0.0391, 1.7),
        "N3" => (-0.12604, 1.7),
        "O" => (-0.03128, 1.4),
        "O2" | "O3" => (-0.06877, 1.4),
        "OH" | "OS" | "OW" => (-0.04255, 1.6),
        "S" => (0.00506, 1.85),
        "SH" => (0.02576, 2.0),
        _ => return None,
    };
    Some(values)
}

/// Desolvation energy and radius of a heavy atom.
///
/// Returns `None` if there are no parameters for the atom.
pub fn atom_solvation(residue_name: &str, atom_name: &str, amber_type: &str) -> Option<(f64, f64)> {
    // Special cases
    let (residue_name, atom_name) = match (residue_name, atom_name) {
        (_, "OXT") => ("ASP", "OD1"),
        ("CYX", name) => ("CYS", name),
        ("HSD" | "HID", name) => ("HIP", name),
        ("HSP", name) => ("HIP", name),
        ("HSE", name) => ("HIE", name),
        names => names,
    };
    match asp_type(residue_name, atom_name) {
        Some(asp) => Some((ASP_TYPE_ENERGIES[asp], ASP_TYPE_RADII[asp])),
        None => amber_solvation(amber_type),
    }
}
