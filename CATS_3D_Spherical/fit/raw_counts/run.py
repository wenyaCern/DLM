"""Prepare native raw counts and run a fresh baseline pre-fit on every invocation."""

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
import ROOT as R

from baseline import baseline_mask, baseline_prefit

R.gROOT.SetBatch(True)
R.TH1.AddDirectory(False)


def opened(path):
    f = R.TFile.Open(str(path))
    if not f or f.IsZombie() or f.TestBit(R.TFile.kRecovered):
        raise ValueError(f"Invalid ROOT file: {path}")
    return f


def overlap(edges):
    if not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0):
        raise ValueError("Data bin edges must be finite and strictly increasing")
    fine = np.linspace(-0.2, 0.2, 201)
    w = (
        np.maximum(
            0,
            np.minimum(edges[1:, None], fine[None, 1:])
            - np.maximum(edges[:-1, None], fine[None, :-1]),
        )
        / np.diff(edges)[:, None]
    )
    if not np.allclose(w.sum(axis=1), 1, atol=1e-10, rtol=0):
        raise ValueError("Data axes must lie within the internal [-0.2,0.2] grid")
    return w


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["raw-input", "lambda-file", "lambda-object", "smearing-file", "smearing-group"]:
        p.add_argument("--" + key, required=True)
    p.add_argument("--kernel", type=Path)
    p.add_argument("--output-directory", type=Path)
    p.add_argument("--long-lived", type=float, required=True)
    p.add_argument("--source", choices=["gaussian"], default="gaussian")
    p.add_argument("--check-input", action="store_true")
    p.add_argument("--binary", type=Path)
    args = p.parse_args()
    if not 0 <= args.long_lived < 1:
        p.error("long-lived must be in [0,1)")
    raw = opened(args.raw_input)
    lf = opened(args.lambda_file)
    sf = opened(args.smearing_file)
    hs = [raw.Get(n) for n in ["hSE", "hME"]]
    if any(not h or not h.InheritsFrom("TH3") for h in hs):
        raise ValueError("Require hSE and hME TH3")

    def axes(h):
        return [h.GetXaxis(), h.GetYaxis(), h.GetZaxis()]

    def edges(h):
        return [np.array([a.GetBinLowEdge(i) for i in range(1, a.GetNbins() + 2)]) for a in axes(h)]

    ee = edges(hs[0])
    em = edges(hs[1])
    if any(not np.array_equal(a, b) for a, b in zip(ee, em)):
        raise ValueError("SE/ME axis mismatch")
    shape = tuple(len(e) - 1 for e in ee)
    indices = list(np.ndindex(shape))

    def values(h):
        return np.array([h.GetBinContent(*(i + 1 for i in ix)) for ix in indices])

    s, m = map(values, hs)
    for h, v in zip(hs, [s, m]):
        if not np.isfinite(v).all() or np.any(v < 0):
            raise ValueError("Invalid raw counts")
        if not np.allclose(v, np.rint(v), atol=1e-7, rtol=0):
            raise ValueError("PML requires unweighted raw counts")
        variance = np.array([h.GetBinError(*(i + 1 for i in ix)) ** 2 for ix in indices])
        if not np.allclose(variance, v, rtol=1e-6, atol=1e-5):
            raise ValueError("Weighted counts/Sumw2 incompatible with Poisson likelihood")
        if abs(h.Integral(0, shape[0] + 1, 0, shape[1] + 1, 0, shape[2] + 1) - v.sum()) > 1e-5:
            raise ValueError("Nonzero flow bins")
    centers = [(e[:-1] + e[1:]) / 2 for e in ee]
    q = np.stack(np.meshgrid(*centers, indexing="ij"), axis=-1).reshape(-1, 3)
    Q = np.linalg.norm(q, axis=1)
    wedge = (Q >= 0.12) & (Q < 0.18) & (abs(q[:, 1]) > abs(q[:, 0]) + 0.04)
    if min(s[wedge].sum(), m[wedge].sum()) <= 0:
        raise ValueError("Empty normalization wedge")
    exposure = s[wedge].sum() / m[wedge].sum()
    lh = lf.Get(args.lambda_object)
    if not lh or lh.GetDimension() != 1:
        raise ValueError("Missing lambda histogram")
    if lh.GetXaxis().GetXmin() > 0 or lh.GetXaxis().GetXmax() < np.sqrt(3) * 0.1:
        raise ValueError("Lambda range too short")
    if any(
        not np.isfinite(lh.GetBinContent(i)) or not 0 <= lh.GetBinContent(i) <= 1
        for i in range(1, lh.GetNbinsX() + 1)
    ):
        raise ValueError("Invalid lambda probability")
    responses = []
    for name in ["out", "side", "long"]:
        h = sf.Get(args.smearing_group + "/hTrueQ" + name + "VsQ" + name)
        if not h or not h.InheritsFrom("TH2"):
            raise ValueError("Missing response " + name)
        for a in [h.GetXaxis(), h.GetYaxis()]:
            if a.GetNbins() != 200 or not np.allclose(
                [a.GetBinLowEdge(i) for i in range(1, 202)], np.linspace(-0.2, 0.2, 201), atol=1e-7
            ):
                raise ValueError("Response must have 200 uniform truth/reco bins in +/-0.2")
        for j in range(1, 201):
            vals = [h.GetBinContent(i, j) for i in range(202)]
            if any(not np.isfinite(v) or v < 0 for v in vals) or sum(vals) <= 0:
                raise ValueError("Invalid/empty response column")
        responses.append(h)
    ow = [overlap(e) for e in ee]
    print(
        json.dumps(
            {
                "shape": shape,
                "SE": float(s.sum()),
                "ME": float(m.sum()),
                "exposure": float(exposure),
                "wedge_bins": int(wedge.sum()),
                "baseline_bins": int(baseline_mask(q, s, m).sum()),
                "source_bins": int(((np.max(abs(q), axis=1) < 0.12) & (s + m > 0)).sum()),
            },
            indent=2,
        )
    )
    if args.check_input:
        print("CHECK PASSED: no baseline pre-fit or source fit performed.")
        return
    if not args.kernel or not args.kernel.is_file():
        p.error("A compatible kernel file is required")
    if args.kernel.stat().st_size != 4037760:
        p.error("Expected the PW96 spherical kernel (4037760 bytes)")
    if not args.output_directory:
        p.error("A new output directory is required")
    out = args.output_directory.resolve()
    if out.exists():
        p.error("Output directory must not already exist")
    # Create output only after all inputs have passed validation. Never modify inputs.
    out.mkdir(parents=True)
    bg, report = baseline_prefit(q, s, m, exposure)
    (out / "baseline_prefit.json").write_text(json.dumps(report, indent=2))
    if report["migrad_status"] != 0 or not np.isfinite(bg).all() or np.any(bg <= 0):
        raise RuntimeError("Baseline pre-fit failed; source fit not started")
    # Redistribute selected ME over overlapping 2 MeV cells, uniform within each native bin.
    selected = np.where(wedge, m, 0).reshape(shape)
    selected /= selected.sum()
    nw = np.einsum("ijk,ia,jb,kc->abc", selected, *ow, optimize=True)
    if not np.isclose(nw.sum(), 1):
        raise RuntimeError("Normalization weights do not sum to one")
    with R.TFile(str(out / "inputs.root"), "RECREATE"):
        for h, n in zip(hs, ["same", "mixed"]):
            h.Write(n)
        # Keep fractional values even for integer count histograms.
        data = R.TH3D(
            "data", ";qout;qside;qlong", shape[0], ee[0], shape[1], ee[1], shape[2], ee[2]
        )
        background = data.Clone("background_at_mean")
        for ix, sv, mv, bv in zip(indices, s, m, bg):
            ijk = tuple(i + 1 for i in ix)
            cv = float(sv / exposure / mv) if mv > 0 else 0
            data.SetBinContent(*ijk, cv)
            data.SetBinError(
                *ijk,
                float(np.sqrt(sv / (exposure * mv) ** 2 + sv * sv / (exposure**2 * mv**3)))
                if mv > 0
                else 0,
            )
            background.SetBinContent(*ijk, float(bv))
            background.SetBinError(*ijk, 0)
        data.Write()
        background.Write()
        for a, n in enumerate(["meanout", "meanside", "meanlong"]):
            h = data.Clone(n)
            h.Reset()
            for ix, v in zip(indices, q[:, a]):
                h.SetBinContent(*(i + 1 for i in ix), float(v))
            h.Write()
        lh.Write("lambda_gen")
        for h, n in zip(responses, ["responseout", "responseside", "responselong"]):
            h.Write(n)
        R.TParameter("double")("exposure", float(exposure)).Write()
        seed = R.TH1D("initial_parameters", "", 4, 0, 4)
        for i, v in enumerate([6, 6, 7, 0], 1):
            seed.SetBinContent(i, v)
        seed.Write()
        h = R.TH3F("normalization_weights", "", 200, -0.2, 0.2, 200, -0.2, 0.2, 200, -0.2, 0.2)
        # ROOT stores x fastest, including flow cells.
        buf = np.frombuffer(h.GetArray(), dtype=np.float32, count=h.GetNcells()).reshape(
            202, 202, 202
        )
        buf[1:-1, 1:-1, 1:-1] = nw.transpose(2, 1, 0)
        h.Write()
    (out / "radial_wavefunction_legendre.bin").symlink_to(args.kernel.resolve())
    (out / "input_provenance.json").write_text(json.dumps(vars(args), default=str, indent=2))
    binary = args.binary
    if binary is None:
        base = Path(__file__).resolve().parents[2]
        build = base / "build_raw_counts"
        subprocess.run(
            ["cmake", "-S", str(base), "-B", str(build), "-DCMAKE_BUILD_TYPE=Release"], check=True
        )
        subprocess.run(
            [
                "cmake",
                "--build",
                str(build),
                "--target",
                "fit_CATS3D_Spherical_rawCounts",
                "--parallel",
                "2",
            ],
            check=True,
        )
        binary = build / "bin/fit_CATS3D_Spherical_rawCounts"
    (out / "fresh_baseline.ticket").write_text(
        "Fresh baseline prepared for this invocation only.\n"
    )
    with (out / "fit.log").open("w") as log:
        subprocess.run(
            [str(binary.resolve()), str(out), "gaussian", str(args.long_lived)],
            stdout=log,
            stderr=log,
            check=True,
        )
    print(out / "fit_result.root")


if __name__ == "__main__":
    main()
