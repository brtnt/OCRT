"""One-nm solar-weighted gas quadrature for the coupled inelastic worker."""
import hashlib
import json
import math
from pathlib import Path
from threading import RLock

import numpy as np


WINDOWS = {"o2b": (684., 698.), "o2a": (748., 781.), "h2o": (927., 958.)}


def _spectrum(directory, info):
    pieces = []
    for part in info["pieces"]:
        path = directory / part["file"]
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
            if digest.hexdigest() != part["sha256"]:
                raise ValueError(f"Resolved gas spectrum checksum mismatch: {path}")
            stream.seek(0)
            with np.load(stream, allow_pickle=False) as f:
                layers, tau, solar, z, col = (f[k] for k in ("layer_tau", "tau", "F0", "z", "column"))
        if layers.shape != (info["layer_count"], part["count"]) or tau.shape != solar.shape or len(tau) != part["count"]:
            raise ValueError(f"Invalid dimensions in resolved gas asset {path}")
        pieces.append((layers, tau, solar))
    layers, tau, solar = (np.concatenate(items, axis=-1) if len(items) > 1 else items[0]
                         for items in zip(*pieces))
    wave = info["start_nm"] + np.arange(tau.size) * info["step_nm"]
    if abs(wave[-1] - info["end_nm"]) > 1e-9:
        raise ValueError("Incomplete fine wavelength grid")
    return wave, tau, layers, solar, z, col


def _stratum(wave, tau, solar, lo, hi, step):
    """Integrate exact endpoints, including grids with fractional-nm centres."""
    end_idx = np.array([(lo-wave[0])/step, (hi-wave[0])/step])
    snapped = np.rint(end_idx).astype(int)
    if np.all(np.abs(end_idx - snapped) < 1e-7):
        section = slice(snapped[0], snapped[1]+1)
        weight = step * solar[section].copy()
        weight[[0, -1]] *= .5
        return wave[section], tau[section], weight
    inner = wave[np.searchsorted(wave,lo,side="right"):np.searchsorted(wave,hi,side="left")]
    w = np.r_[lo, inner, hi]
    edges = np.diff(w)
    width = .5 * (np.r_[edges, 0.] + np.r_[0., edges])
    return w, np.interp(w, wave, tau), width * np.interp(w, wave, solar)


def _profile_at(x, wave, layers):
    j = min(np.searchsorted(wave, x), wave.size-1)
    if j == 0 or x == wave[j]:
        return layers[:, j]
    fraction = (x-wave[j-1]) / (wave[j]-wave[j-1])
    return layers[:, j-1] + fraction * (layers[:, j]-layers[:, j-1])


class GasBands:
    """Resolve only atmospheres and columns represented by the installed spectra.

    band() returns None when the native gas lookup should remain in force.
    nodes() returns (stratum, representative vacuum nm, integrated solar W/m2,
    native layer profile [lower km, upper km, vertical tau, nominal column]).
    """
    def __init__(self, ocrt_c_root, scene, *, asset_dir=None):
        self.root = Path(ocrt_c_root)
        self.directory = Path(asset_dir) if asset_dir is not None else self.root.parent / "OCRT_Inelastic/data/gas_bands"
        self._spectra = {}
        self._meta = None
        self._lock = RLock()
        self.diagnostics = []
        self._disabled = set()
        self._water_key = "h2o"
        self._pwv = self._oxygen = -1.
        profile = "usstd76"
        pressure = 1013.25
        self.sza = 0.
        # The native parser applies repeated options and aliases left to right.
        for i, arg in enumerate(scene):
            if arg in ("--atm-profile", "--gas-profile"):
                profile = scene[i+1]
            elif arg in ("--pressure", "--surface-pressure"):
                pressure = float(scene[i+1])
            elif arg == "--no-rayleigh" or (arg == "--rayleigh" and scene[i+1] == "off"):
                pressure = 0.
            elif arg == "--rayleigh" and scene[i+1] == "on" and pressure <= 0:
                pressure = 1013.25
            elif arg in ("--gas-column-h2o", "--pwv-g-cm"):
                self._pwv = float(scene[i+1])
            elif arg == "--gas-column-o2":
                self._oxygen = float(scene[i+1])
            elif arg == "--sza":
                self.sza = float(scene[i+1])
        if not 0 <= self.sza < 90:
            raise ValueError("Resolved inelastic gas transport requires a daytime solar zenith angle below 90 degrees")
        self.mu = math.cos(math.radians(self.sza))
        if profile != "usstd76":
            self._disabled.update(WINDOWS)
            self.diagnostics.append(f"Native gas lookup retained: resolved spectra cover AFGL usstd76; requested {profile}.")
        else:
            # Native --pressure (including --no-rayleigh) changes only Rayleigh
            # optical depth; line broadening uses the independent AFGL profile.
            if pressure != 1013.25:
                self.diagnostics.append(f"Rayleigh pressure {pressure:g} hPa leaves the AFGL gas-line profiles in force. The 0.1% Rrs comparison used 1013.25 hPa.")
            if self._oxygen == 0:
                self._disabled.update(("o2a", "o2b"))
                self.diagnostics.append("O2 column is zero; no resolved oxygen absorption is applied.")
            if self._pwv == 0:
                self._disabled.add("h2o")
                self.diagnostics.append("H2O column is zero; no resolved water-vapour absorption is applied.")

    def _load_manifest(self):
        if self._meta is not None:
            return
        with (self.directory / "spectra.json").open(encoding="utf8") as f:
            meta = json.load(f)
        if meta["version"] != 1 or meta["profile"] != "usstd76":
            raise ValueError("Unknown resolved gas spectrum data format")
        profile = np.loadtxt(self.root / "inputs/afgl_atm/afgl_usstd76.dat", encoding="utf8")
        digest = hashlib.sha256(profile.astype("<f8").tobytes()).hexdigest()
        if digest != meta["afgl_numeric_sha256"]:
            self._disabled.update(WINDOWS)
            self.diagnostics.append("Native gas lookup retained: installed AFGL usstd76 numbers differ from the atmosphere used to generate the resolved spectra.")
        else:
            default_o2 = meta["assets"]["o2a"]["default_column_cm2"]
            if self._oxygen > 0 and not math.isclose(self._oxygen, default_o2, rel_tol=5e-6):
                self._disabled.update(("o2a", "o2b"))
                self.diagnostics.append("Native O2 lookup retained for the requested nonstandard oxygen column.")
            if self._pwv > 0:
                scale = self._pwv / meta["nominal_pwv_g_cm2"]
                if math.isclose(scale, .5, rel_tol=5e-6) or math.isclose(scale, 2., rel_tol=5e-6):
                    self._water_key = "h2o_dry" if scale < 1 else "h2o_humid"
                    self.diagnostics.append("This PWV has resolved H2O line profiles at 935–936 nm only; other water-vapour wavelengths retain the native lookup.")
                elif not math.isclose(scale, 1., rel_tol=5e-6):
                    self._disabled.add("h2o")
                    self.diagnostics.append("Native H2O lookup retained for the requested nonstandard water-vapour column.")
        self._meta = meta

    def band(self, wavelength_nm):
        center = float(wavelength_nm)
        for gas, (first, last) in WINDOWS.items():
            if not first <= center <= last or gas in self._disabled:
                continue
            with self._lock:
                self._load_manifest()
            if gas in self._disabled:
                return None
            if gas == "h2o" and self._water_key != "h2o" and not 935. <= center <= 936.:
                return None
            return gas
        return None

    def treatment(self, wavelength_nm):
        """Report the treatment of the requested output bin independently of source bands."""
        center = float(wavelength_nm)
        for gas, (first, last) in WINDOWS.items():
            if first <= center <= last:
                column = self._pwv if gas == "h2o" else self._oxygen
                if column == 0:
                    return "native_zero_column"
                return "integrated_1nm" if self.band(center) else "native_unsupported"
        return "outside_band"

    def nodes(self, wavelength_nm, excitation=False):
        center = float(wavelength_nm)
        gas = self.band(center)
        if gas is None:
            raise ValueError(f"No resolved 1 nm gas band at {center:g} nm for this scene")
        key = self._water_key if gas == "h2o" else gas
        info = self._meta["assets"][key]
        with self._lock:
            if key not in self._spectra:
                self._spectra[key] = _spectrum(self.directory, info)
        wave, tau, layers, solar, z, column = self._spectra[key]
        if excitation:
            segments, groups = 2, 4
        elif gas == "o2a":
            # 70 degrees passed with two groups; 75 required four at 761 nm.
            # Refine immediately above 70 for fractional centres overlapping that bin.
            segments, groups = 1, (4 if self.sza > 70 and 760. < center < 762. else 2)
        else:
            segments, groups = 4, 2
        result = []
        for seg in range(segments):
            lo = center - .5 + seg/segments
            w, t, sw = _stratum(wave, tau, solar, lo, lo+1/segments, info["step_nm"])
            order = np.argsort(t, kind="stable")
            t, w, sw = t[order], w[order], sw[order]
            cuts = np.r_[0, 1+np.searchsorted(np.cumsum(sw), sw.sum()*np.arange(1,groups)/groups), len(w)]
            for a, b in zip(cuts[:-1], cuts[1:]):
                dt, weight = t[a:b], sw[a:b]
                # Shift by the minimum to retain deep line cores at long slant paths.
                smallest = dt[0]
                trans = np.average(np.exp(-(dt-smallest)/self.mu), weights=weight)
                effective = max(0., smallest - self.mu*math.log(trans))
                i = a + int(np.argmin(abs(dt-effective)))
                profile = _profile_at(w[i], wave, layers)
                if t[i] > 0:
                    profile = profile * (effective/t[i])
                node = float(np.average(w[a:b], weights=weight))
                result.append((seg, node, float(weight.sum()), np.column_stack((z[:-1], z[1:], profile, column))))
        return result
