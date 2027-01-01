"""Reader of the electronic annex of ICRP Publication 133 (specific absorbed
fractions for the reference adults).

The annex is a zip file distributed by ICRP with the publication
(safs_and_masses_for_icrp_133.zip). It is (c) ICRP and is not part of this
repository: download it and pass its path. Its layout, from its readme:

- rcp-<am|af>_<photon|electron|alpha>_2016-08-12.SAF: 5 header records (the
  4th lists the energies in MeV), then one record per target-source pair:
  target (10 characters), "<-", source (10), n SAFs (E10, kg^-1), Ecut, Icut;
- torgans_2016-08-12.NDX: the 43 target regions with their masses (kg) for
  the male and the female, which include the blood of the region;
- sregions_2016-08-12.NDX: the 79 source regions and their masses.
"""
import math
import zipfile

PARTICLES = ("photon", "electron", "alpha")


class Annex:
    def __init__(self, path):
        self.zip = zipfile.ZipFile(path)
        self.names = self.zip.namelist()
        self._saf = {}
        self.target_mass = self._target_masses()

    def _read(self, prefix):
        name = next(n for n in self.names if n.startswith(prefix))
        return self.zip.read(name).decode("latin-1").splitlines()

    def _target_masses(self):
        out = {"am": {}, "af": {}}
        for line in self._read("torgans_"):
            t = line.split()
            if len(t) == 3:
                try:
                    m, f = float(t[1]), float(t[2])
                except ValueError:
                    continue
                out["am"][t[0]] = m
                out["af"][t[0]] = f
        return out

    def table(self, phantom, particle):
        """(energies in MeV, {(target, source): [SAF per energy]})."""
        key = (phantom, particle)
        if key not in self._saf:
            lines = self._read(f"rcp-{phantom}_{particle}_")
            n = 24 if particle == "alpha" else 28
            energies = [float(x) for x in lines[3][22:22 + 10 * n].split()]
            assert len(energies) == n, energies
            pairs = {}
            for line in lines[5:]:
                if "<-" not in line:
                    continue
                target = line[0:10].strip()
                source = line[12:22].strip()
                safs = [float(line[22 + 10 * i:32 + 10 * i]) for i in range(n)]
                pairs[(target, source)] = safs
            self._saf[key] = (energies, pairs)
        return self._saf[key]

    def saf(self, phantom, particle, target, source, energy):
        """SAF (kg^-1) at `energy` (MeV), log-log interpolated."""
        energies, pairs = self.table(phantom, particle)
        values = pairs[(target, source)]
        for i in range(len(energies) - 1):
            e0, e1 = energies[i], energies[i + 1]
            if e0 <= energy <= e1:
                v0, v1 = values[i], values[i + 1]
                if energy == e0:
                    return v0
                if energy == e1:
                    return v1
                if v0 <= 0 or v1 <= 0 or e0 <= 0:
                    return v0 + (v1 - v0) * (energy - e0) / (e1 - e0)
                t = math.log(energy / e0) / math.log(e1 / e0)
                return math.exp(math.log(v0) + t * math.log(v1 / v0))
        raise ValueError(f"energy {energy} MeV outside the table")

    def absorbed_fraction(self, phantom, particle, target, source, energy):
        """SAF times the target mass of the annex (blood included)."""
        return self.saf(phantom, particle, target, source, energy) * self.target_mass[phantom][target]
