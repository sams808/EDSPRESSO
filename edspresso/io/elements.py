"""Element symbols by atomic number.

Nomenclature only (no physical values). Source: IUPAC Periodic Table of the Elements
(symbols for Z = 1..103). Physical data (line energies, atomic weights) come from
cited libraries elsewhere, never from this module.
"""

from __future__ import annotations

_SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
    "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb "
    "Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr"
).split()

assert len(_SYMBOLS) == 103


def symbol(z: int) -> str:
    z = int(z)
    if 1 <= z <= len(_SYMBOLS):
        return _SYMBOLS[z - 1]
    return f"Z{z}"


def atomic_number(sym: str) -> int:
    return _SYMBOLS.index(sym.strip().capitalize()) + 1
