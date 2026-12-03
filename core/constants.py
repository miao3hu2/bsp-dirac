"""CODATA 2022 constants (https://pml.nist.gov/cuu/Constants/) and lepton natural units."""
from dataclasses import dataclass

ALPHA = 0.0072973525643
HBARC_MEV_FM = 197.3269804
ELECTRON_MASS_MEV = 0.51099895069
MUON_MASS_MEV = 105.6583755
ELECTRON_MUON_MASS_RATIO = 0.00483633170


@dataclass(frozen=True)
class LeptonUnits:
    """Natural units hbar = c = m_lepton = 1."""
    length_fm: float
    energy_kev: float

    def from_fm(self, length_fm):
        return length_fm / self.length_fm

    def to_fm(self, length):
        return length * self.length_fm


ELECTRON = LeptonUnits(length_fm=HBARC_MEV_FM / ELECTRON_MASS_MEV, energy_kev=ELECTRON_MASS_MEV * 1e3)
MUON = LeptonUnits(length_fm=HBARC_MEV_FM / ELECTRON_MASS_MEV * ELECTRON_MUON_MASS_RATIO, energy_kev=MUON_MASS_MEV * 1e3)
