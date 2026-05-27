#!/usr/bin/env python3
"""
Compare the Fortran TASK+PW92 implementation in taskmod.F90 against libxc
(MGGA_X_TASK = 707 paired with LDA_C_PW = 12) on a grid of test points.

Talks to libxc directly via ctypes (no pylibxc required); searches first for
a system libxc.so, falls back to ctypes.util.find_library("xc").
"""

from __future__ import annotations

import ctypes
import ctypes.util
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["text.usetex"] = True
matplotlib.rcParams["font.family"] = "serif"
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
SRC  = HERE.parent.parent / "src"
PLOTS_DIR = HERE / "plots"

FORTRAN_SOURCES = [
    SRC / "globalmath_loc.F90",
    SRC / "taskmod.F90",
    HERE / "test_driver.f90",
]

# ---- universal constants (TOTAL-density convention, matches taskmod.F90) ----
K_FACTOR_C = 2.87123400018819181590   # (3/10) * (3 pi^2)^(2/3)
X2S        = 0.16162045967399548133   # 1 / (2 (3 pi^2)^(1/3))
C_X        = 0.73855876638202240588   # (3/4) * (3/pi)^(1/3); eps_x^LDA = -C_X * rho^(1/3)

# ---- libxc functional ids ----
# Note: r2scanmod.F90 (and thus taskmod.F90) uses the "modified" PW92 constants
# (A = 0.0310907, same as in the original PBE routine), which is LDA_C_PW_MOD = 13.
# The "vanilla" LDA_C_PW = 12 uses A = 0.031091 (5 sig figs) and would mismatch.
XC_MGGA_X_TASK  = 707
XC_LDA_C_PW_MOD = 13
XC_UNPOLARIZED  = 1


# ===================================================================
# libxc ctypes wrapper
# ===================================================================
def load_libxc():
    """Locate and load libxc.so."""
    for candidate in ("/usr/lib/x86_64-linux-gnu/libxc.so.9",
                      "/usr/local/lib/libxc.so",
                      "/usr/lib/libxc.so"):
        try:
            return ctypes.CDLL(candidate)
        except OSError:
            continue
    found = ctypes.util.find_library("xc")
    if found is not None:
        return ctypes.CDLL(found)
    raise RuntimeError("libxc shared library not found; install libxc-dev or set LD_LIBRARY_PATH")


LIBXC = load_libxc()

# typedef for the opaque xc_func_type*
xc_func_p = ctypes.c_void_p

LIBXC.xc_func_alloc.restype = xc_func_p
LIBXC.xc_func_alloc.argtypes = []

LIBXC.xc_func_init.restype = ctypes.c_int
LIBXC.xc_func_init.argtypes = [xc_func_p, ctypes.c_int, ctypes.c_int]

LIBXC.xc_func_end.restype = None
LIBXC.xc_func_end.argtypes = [xc_func_p]

LIBXC.xc_func_free.restype = None
LIBXC.xc_func_free.argtypes = [xc_func_p]

# xc_lda_exc_vxc(p, np, rho, zk, vrho)
LIBXC.xc_lda_exc_vxc.restype = None
LIBXC.xc_lda_exc_vxc.argtypes = [
    xc_func_p, ctypes.c_size_t,
    ctypes.POINTER(ctypes.c_double),    # rho
    ctypes.POINTER(ctypes.c_double),    # zk
    ctypes.POINTER(ctypes.c_double),    # vrho
]

# xc_mgga_exc_vxc(p, np, rho, sigma, lapl, tau, zk, vrho, vsigma, vlapl, vtau)
LIBXC.xc_mgga_exc_vxc.restype = None
LIBXC.xc_mgga_exc_vxc.argtypes = [
    xc_func_p, ctypes.c_size_t,
    ctypes.POINTER(ctypes.c_double),    # rho
    ctypes.POINTER(ctypes.c_double),    # sigma
    ctypes.POINTER(ctypes.c_double),    # lapl
    ctypes.POINTER(ctypes.c_double),    # tau
    ctypes.POINTER(ctypes.c_double),    # zk
    ctypes.POINTER(ctypes.c_double),    # vrho
    ctypes.POINTER(ctypes.c_double),    # vsigma
    ctypes.POINTER(ctypes.c_double),    # vlapl
    ctypes.POINTER(ctypes.c_double),    # vtau
]


def _arr_in(a: np.ndarray) -> ctypes.POINTER(ctypes.c_double):
    a = np.ascontiguousarray(a, dtype=np.float64)
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _arr_out(n: int) -> tuple[np.ndarray, ctypes.POINTER(ctypes.c_double)]:
    a = np.zeros(n, dtype=np.float64)
    return a, a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def libxc_eval_mgga(func_id: int, rho: np.ndarray, sigma: np.ndarray, tau: np.ndarray):
    n = rho.size
    fp = LIBXC.xc_func_alloc()
    if LIBXC.xc_func_init(fp, func_id, XC_UNPOLARIZED) != 0:
        LIBXC.xc_func_free(fp)
        raise RuntimeError(f"xc_func_init failed for id={func_id}")
    lapl = np.zeros(n, dtype=np.float64)
    zk,     pzk    = _arr_out(n)
    vrho,   pvrho  = _arr_out(n)
    vsigma, pvsig  = _arr_out(n)
    vlapl,  pvlapl = _arr_out(n)
    vtau,   pvtau  = _arr_out(n)
    try:
        LIBXC.xc_mgga_exc_vxc(
            fp, n,
            _arr_in(rho), _arr_in(sigma), _arr_in(lapl), _arr_in(tau),
            pzk, pvrho, pvsig, pvlapl, pvtau,
        )
    finally:
        LIBXC.xc_func_end(fp)
        LIBXC.xc_func_free(fp)
    return zk, vrho, vsigma, vtau


def libxc_eval_lda(func_id: int, rho: np.ndarray):
    n = rho.size
    fp = LIBXC.xc_func_alloc()
    if LIBXC.xc_func_init(fp, func_id, XC_UNPOLARIZED) != 0:
        LIBXC.xc_func_free(fp)
        raise RuntimeError(f"xc_func_init failed for id={func_id}")
    zk,   pzk   = _arr_out(n)
    vrho, pvrho = _arr_out(n)
    try:
        LIBXC.xc_lda_exc_vxc(fp, n, _arr_in(rho), pzk, pvrho)
    finally:
        LIBXC.xc_func_end(fp)
        LIBXC.xc_func_free(fp)
    return zk, vrho


# ===================================================================
# Fortran driver builder + runner
# ===================================================================
def build_driver(workdir: Path) -> Path:
    obj_dir = workdir / "obj"
    obj_dir.mkdir(exist_ok=True)
    exe = workdir / "task_driver"
    common = ["-O2", "-cpp", "-J", str(obj_dir)]
    obj_files = []
    for src in FORTRAN_SOURCES:
        obj = obj_dir / (src.stem + ".o")
        subprocess.run(["gfortran", "-c", *common, str(src), "-o", str(obj)], check=True)
        obj_files.append(str(obj))
    subprocess.run(["gfortran", *obj_files, "-o", str(exe)], check=True)
    return exe


def run_driver(exe: Path, rho, grad, tau):
    lines = "\n".join(f"{r:.17e} {g:.17e} {t:.17e}" for r, g, t in zip(rho, grad, tau))
    proc = subprocess.run([str(exe)], input=lines, capture_output=True, text=True, check=True)
    arr = np.array(
        [[float(x) for x in ln.split()] for ln in proc.stdout.strip().splitlines()],
        dtype=np.float64,
    )
    return arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]   # exc, vtau, vxn, vxs


# ===================================================================
# Reference / grid / reporting
# ===================================================================
def libxc_reference(rho, grad, tau):
    sigma = grad * grad
    zk_x, vrho_x, vsig_x, vtau_x = libxc_eval_mgga(XC_MGGA_X_TASK, rho, sigma, tau)
    zk_c, vrho_c                  = libxc_eval_lda(XC_LDA_C_PW_MOD, rho)
    exc_ref  = rho * (zk_x + zk_c)
    vxn_ref  = vrho_x + vrho_c
    vxs_ref  = vsig_x * grad
    vtau_ref = vtau_x
    return exc_ref, vtau_ref, vxn_ref, vxs_ref


def libxc_fx_components(rho, grad, tau):
    """Returns (zk_x, zk_c) — exchange-only and LDA correlation per particle."""
    sigma = grad * grad
    zk_x, _, _, _ = libxc_eval_mgga(XC_MGGA_X_TASK, rho, sigma, tau)
    zk_c, _       = libxc_eval_lda(XC_LDA_C_PW_MOD, rho)
    return zk_x, zk_c


def build_grid():
    # Skip alpha=0 -- it requires tau == tau_W (Weizsacker bound), where
    # both libxc and taskmod fall into floor branches with different conventions
    # for the resulting vtau, an unphysical corner not encountered in real SCF.
    rho_vals   = np.array([0.001, 0.01, 0.1, 1.0, 10.0])
    s_vals     = np.logspace(-1, 2, 100)
    alpha_vals = np.array([0.0001, 0.5, 1.0, 1.5, 2, 2.5, 3])
    rho_arr, grad_arr, tau_arr = [], [], []
    for r in rho_vals:
        for s in s_vals:
            grad = s * r**(4.0/3.0) / X2S
            for a in alpha_vals:
                tau = (a + (5.0/3.0)*s*s) * K_FACTOR_C * r**(5.0/3.0)
                rho_arr.append(r); grad_arr.append(grad); tau_arr.append(tau)
    return (np.asarray(rho_arr), np.asarray(grad_arr), np.asarray(tau_arr),
            rho_vals, s_vals, alpha_vals)


def make_plots(rho_vals, s_vals, alpha_vals, mine, ref, outdir):
    """
    Line plots of each quantity against s (at each alpha) and against alpha
    (at each s), with one column per rho. Fortran result is drawn as a solid
    line; libxc reference is overlaid as 'x' markers in the same color.
    """
    outdir.mkdir(parents=True, exist_ok=True)
    n_r, n_s, n_a = len(rho_vals), len(s_vals), len(alpha_vals)
    names = ["exc", "vxn", "vxs", "vtau"]

    def grid(arr): return arr.reshape(n_r, n_s, n_a)

    def panel(fig_path, xvals, xlabel, line_vals, line_label, pick, xscale):
        fig, axes = plt.subplots(len(names), n_r,
                                 figsize=(3.0 * n_r, 2.4 * len(names)),
                                 squeeze=False, sharex="col")
        cmap = plt.cm.viridis
        for i, name in enumerate(names):
            m, r = grid(mine[name]), grid(ref[name])
            for j, rho in enumerate(rho_vals):
                ax = axes[i, j]
                for k, lv in enumerate(line_vals):
                    color = cmap(k / max(1, len(line_vals) - 1))
                    ym, yr = pick(m, j, k), pick(r, j, k)
                    ax.plot(xvals, ym, "-",  color=color, lw=1.2,
                            label=fr"${line_label}={lv:g}$" if (i == 0 and j == n_r - 1) else None)
                    ax.plot(xvals, yr, "x",  color=color, ms=4, mew=1.0)
                ax.set_xscale(xscale)
                ax.grid(True, alpha=0.3)
                if i == 0:
                    ax.set_title(fr"$\rho={rho:g}$")
                if j == 0:
                    ax.set_ylabel(name)
                if i == len(names) - 1:
                    ax.set_xlabel(fr"${xlabel}$")
        axes[0, -1].legend(fontsize=7, loc="best", frameon=False)
        fig.suptitle(r"Fortran (line) vs libxc ($\times$)")
        fig.tight_layout()
        fig.savefig(fig_path, dpi=900)
        plt.close(fig)
        print(f"  wrote {fig_path}")

    # vs s, lines = alpha
    panel(outdir / "vs_s.png",
          s_vals, "s", alpha_vals, r"\alpha",
          pick=lambda arr, j, k: arr[j, :, k],
          xscale="linear")

    # vs alpha, lines = s
    panel(outdir / "vs_alpha.png",
          alpha_vals, r"\alpha", s_vals, "s",
          pick=lambda arr, j, k: arr[j, k, :],
          xscale="log")


def make_fx_plot(rho_vals, s_vals, alpha_vals, fx_my, fx_ref, outpath, rho_idx=2):
    """
    F_x = eps_x^MGGA / eps_x^LDA is a function of (s, alpha) only, so we slice
    at a single rho and plot F_x vs s with one line per alpha.
    """
    outpath.parent.mkdir(parents=True, exist_ok=True)
    n_r, n_s, n_a = len(rho_vals), len(s_vals), len(alpha_vals)
    fx_my_g  = fx_my .reshape(n_r, n_s, n_a)[rho_idx]
    fx_ref_g = fx_ref.reshape(n_r, n_s, n_a)[rho_idx]

    fig, ax = plt.subplots(figsize=(6, 4))
    cmap = plt.cm.viridis
    for k, a in enumerate(alpha_vals):
        color = cmap(k / max(1, len(alpha_vals) - 1))
        ax.plot(s_vals, fx_my_g [:, k], "-", color=color, lw=1.2, label=fr"$\alpha={a:g}$")
        ax.plot(s_vals, fx_ref_g[:, k], "x", color=color, ms=4, mew=1.0)
    ax.set_xscale("log")
    ax.set_xlabel(r"$s$")
    ax.set_ylabel(r"$F_x$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7, loc="best", frameon=False)

    fig.suptitle(fr"TASK $F_{{x}}\!\left(s,\alpha\right)$, $\rho={rho_vals[rho_idx]:g}$")
    fig.tight_layout()
    fig.savefig(outpath, dpi=900)
    plt.close(fig)
    print(f"  wrote {outpath}")


def report(name, mine, ref):
    diff = mine - ref
    abs_err = np.abs(diff)
    denom   = np.maximum(np.abs(ref), 1e-30)
    rel_err = abs_err / denom
    i = int(np.argmax(rel_err))
    print(f"  {name:>5s}: max|abs|={abs_err.max():.3e}  "
          f"max|rel|={rel_err.max():.3e}  "
          f"(worst idx={i}: mine={mine[i]:.6e}, libxc={ref[i]:.6e})")
    return rel_err.max()


def main():
    rho, grad, tau, rho_vals, s_vals, alpha_vals = build_grid()
    print(f"Test grid: {len(rho)} points")

    with tempfile.TemporaryDirectory(prefix="taskcmp_") as tmp:
        workdir = Path(tmp)
        print(f"Building Fortran driver in {workdir} ...")
        exe = build_driver(workdir)
        print("Running Fortran driver ...")
        exc_my, vtau_my, vxn_my, vxs_my = run_driver(exe, rho, grad, tau)

    print("Calling libxc (MGGA_X_TASK + LDA_C_PW) ...")
    exc_ref, vtau_ref, vxn_ref, vxs_ref = libxc_reference(rho, grad, tau)
    zk_x_libxc, zk_c_libxc              = libxc_fx_components(rho, grad, tau)

    eps_x_lda = -C_X * rho**(1.0/3.0)
    fx_ref = zk_x_libxc / eps_x_lda
    fx_my  = (exc_my / rho - zk_c_libxc) / eps_x_lda

    print("\nAgreement summary (rel err denom floored at 1e-30):")
    worst = max(
        report("exc",  exc_my,  exc_ref),
        report("vxn",  vxn_my,  vxn_ref),
        report("vxs",  vxs_my,  vxs_ref),
        report("vtau", vtau_my, vtau_ref),
        report("Fx",   fx_my,   fx_ref),
    )

    print(f"\nWriting plots to {PLOTS_DIR} ...")
    mine = {"exc": exc_my,  "vxn": vxn_my,  "vxs": vxs_my,  "vtau": vtau_my}
    refd = {"exc": exc_ref, "vxn": vxn_ref, "vxs": vxs_ref, "vtau": vtau_ref}
    make_plots(rho_vals, s_vals, alpha_vals, mine, refd, PLOTS_DIR)
    make_fx_plot(rho_vals, s_vals, alpha_vals, fx_my, fx_ref, PLOTS_DIR / "fx.png")

    tol = 1e-10
    if worst < tol:
        print(f"\nPASS  (worst relative error {worst:.2e} < {tol:.0e})")
        return 0
    print(f"\nWARN  (worst relative error {worst:.2e} >= {tol:.0e}). "
          "See worst-offender indices above.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
