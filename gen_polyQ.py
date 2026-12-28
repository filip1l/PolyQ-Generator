#!/usr/bin/env python3
"""
polyQ Kette (GLN) als alpha-Helix bauen und als PDB speichern.

Atome werden einzeln platziert (Bindungslänge, Winkel, Diederwinkel relativ
zu den 3 Atomen davor, NeRF). Pro Residuum 17 Atome.

N, HN, CA, HA, CB, HB1, HB2, CG, HG1, HG2, CD, OE1, NE2, HE21, HE22, C, O
"""

import numpy as np

L = 20                    # Anzahl Residuen
outname = f"Q_{L}.pdb"

# Längen (Angström)
d_N_CA, d_CA_C, d_C_N, d_C_O = 1.458, 1.525, 1.329, 1.231
d_CA_CB, d_CB_CG, d_CG_CD = 1.530, 1.522, 1.516
d_CD_OE1, d_CD_NE2 = 1.250, 1.328
d_N_H, d_C_H = 1.01, 1.09

# Winkel (Grad)
a_N_CA_C = 110.0
a_CA_C_N = 116.5
a_C_N_CA = 121.7
a_CA_C_O = 120.8
a_N_CA_CB = 110.5
a_CA_CB_CG = 112.7
a_CB_CG_CD = 112.0
a_CG_CD_OE1 = 120.5
a_CG_CD_NE2 = 116.0
a_CD_NE2_H = 120.0
a_tet = 109.5

# alpha-Helix
phi, psi, omega = -57.0, -47.0, 180.0
# Seitenkette
chi1, chi2, chi3 = -60.0, 180.0, 0.0
dih_CB = -122.6     # C-N-CA-CB, L-Aminosäure

order = ["N", "HN", "CA", "HA", "CB", "HB1", "HB2", "CG", "HG1", "HG2",
         "CD", "OE1", "NE2", "HE21", "HE22", "C", "O"]


def unit(v):
    return v / np.linalg.norm(v)


def place(a, b, c, length, angle, dihedral):
    # neues Atom d: Abstand length zu c, Winkel b-c-d, Diederwinkel a-b-c-d
    t, p = np.radians(angle), np.radians(dihedral)
    bc = unit(c - b)
    n = unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    x = -length * np.cos(t)
    y = length * np.sin(t) * np.cos(p)
    z = length * np.sin(t) * np.sin(p)
    return c + x * bc + y * m + z * n


def H_flach(mitte, n1, n2, length):
    # H in der Ebene (für N-H)
    r = -(unit(n1 - mitte) + unit(n2 - mitte))
    return mitte + length * unit(r)


def H_tet(mitte, n1, n2, n3, length):
    # H bei sp3 (für HA)
    r = -(unit(n1 - mitte) + unit(n2 - mitte) + unit(n3 - mitte))
    return mitte + length * unit(r)


def backbone(length):
    n = np.array([0.0, 0.0, 0.0])
    ca = np.array([d_N_CA, 0.0, 0.0])
    w = np.radians(a_N_CA_C)
    c = ca + d_CA_C * np.array([-np.cos(w), np.sin(w), 0.0])
    N, CA, C = [n], [ca], [c]

    for i in range(1, length):
        n_new = place(N[-1], CA[-1], C[-1], d_C_N, a_CA_C_N, psi)
        ca_new = place(CA[-1], C[-1], n_new, d_N_CA, a_C_N_CA, omega)
        c_new = place(C[-1], n_new, ca_new, d_CA_C, a_N_CA_C, phi)
        N.append(n_new)
        CA.append(ca_new)
        C.append(c_new)
    return N, CA, C


def residue(n, ca, c, c_prev):
    at = {"N": n, "CA": ca, "C": c}

    at["HN"] = H_flach(n, c_prev, ca, d_N_H)
    at["CB"] = place(c, n, ca, d_CA_CB, a_N_CA_CB, dih_CB)
    at["HA"] = H_tet(ca, n, c, at["CB"], d_C_H)

    # Seitenkette
    at["CG"] = place(n, ca, at["CB"], d_CB_CG, a_CA_CB_CG, chi1)
    at["HB1"] = place(n, ca, at["CB"], d_C_H, a_tet, chi1 + 120)
    at["HB2"] = place(n, ca, at["CB"], d_C_H, a_tet, chi1 - 120)

    at["CD"] = place(ca, at["CB"], at["CG"], d_CG_CD, a_CB_CG_CD, chi2)
    at["HG1"] = place(ca, at["CB"], at["CG"], d_C_H, a_tet, chi2 + 120)
    at["HG2"] = place(ca, at["CB"], at["CG"], d_C_H, a_tet, chi2 - 120)

    # Amid, planar -> O und N 180 Grad versetzt
    at["OE1"] = place(at["CB"], at["CG"], at["CD"], d_CD_OE1, a_CG_CD_OE1, chi3)
    at["NE2"] = place(at["CB"], at["CG"], at["CD"], d_CD_NE2, a_CG_CD_NE2, chi3 + 180)
    at["HE21"] = place(at["CG"], at["CD"], at["NE2"], d_N_H, a_CD_NE2_H, 180.0)
    at["HE22"] = place(at["CG"], at["CD"], at["NE2"], d_N_H, a_CD_NE2_H, 0.0)

    at["O"] = place(n, ca, c, d_C_O, a_CA_C_O, psi + 180)
    return at


N, CA, C = backbone(L)

# beim ersten Residuum gibt es kein C davor, deshalb ein "falsches" dazubauen (nur für HN)
c_davor = place(C[0], CA[0], N[0], d_C_N, a_C_N_CA, phi)

atoms = []
for i in range(L):
    if i == 0:
        c_prev = c_davor
    else:
        c_prev = C[i - 1]
    res = residue(N[i], CA[i], C[i], c_prev)
    for name in order:
        atoms.append((i + 1, name, res[name]))

#print(len(atoms))

with open(outname, "w") as f:
    f.write(f"REMARK polyQ {L} x GLN, alpha-Helix\n")
    serial = 1
    for resid, name, pos in atoms:
        x, y, z = pos
        # Atomname: 4 Zeichen ab Spalte 13, sonst ab Spalte 14
        if len(name) == 4:
            nm = name
        else:
            nm = " " + name.ljust(3)
        f.write(f"ATOM  {serial:5d} {nm} GLN A{resid:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {name[0]:>2s}\n")
        serial += 1
    f.write("TER\nEND\n")

print(f"{outname}: {L} Residuen, {len(atoms)} Atome")
