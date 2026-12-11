"""Figures for the short talk (talk/talk.tex).

Each figure makes one point, and its labels sit on the plot instead of in a
legend. Every figure is drawn at the size it has on the slide, so the font
sizes on screen are the ones set here. Run from the repo root:
    python talk/make_figures.py
It takes about two minutes and writes PDFs to talk/figures/.

The talk keeps the real parameters in view: a rotor with moment of inertia I,
kicked every T with strength k (an action), has K = kT/I and an effective
Planck constant hbar_eff = hbar T / I. The code's ``hbar`` is hbar_eff.
"""

import argparse
import importlib.util
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
from kicked_rotor import classical, observables, quantum  # noqa: E402

OUT = REPO_ROOT / "talk" / "figures"
TWO_PI = 2 * np.pi

CLASSICAL = "#1f77b4"  # blue, as in the report
QUANTUM = "#ff7f0e"  # orange, as in the report
TEXT = "#222222"
GRID = "#bbbbbb"
FAINT = "#9ecae1"  # light blue for background orbits


def apply_style():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "mathtext.fontset": "dejavusans",
            "font.size": 10,
            "axes.labelsize": 10,
            "axes.titlesize": 10.5,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.edgecolor": "#555555",
            "axes.labelcolor": TEXT,
            "xtick.color": "#555555",
            "ytick.color": "#555555",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": 300,
        }
    )


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf")
    plt.close(fig)


def number_dots(ax, theta, p, count=5):
    """Mark the first ``count`` dots of an orbit with their kick number."""
    for i in range(count):
        ax.plot(theta[i], p[i], "o", ms=9.5, mfc="white", mec=TEXT, mew=1.0, zorder=4)
        ax.text(theta[i], p[i], str(i), ha="center", va="center", fontsize=7, color=TEXT, zorder=5)


def torus_axes(ax):
    ax.set_xlim(0, TWO_PI)
    ax.set_ylim(-np.pi, np.pi)
    ax.set_xticks([0, np.pi, TWO_PI], ["0", r"$\pi$", r"$2\pi$"])
    ax.set_yticks([-np.pi, 0, np.pi], [r"$-\pi$", "0", r"$\pi$"])
    ax.set_xlabel(r"angle $\theta$")
    ax.set_aspect("equal")


def fig_two_runs(K=5.0, n_kicks=30, delta=1e-6):
    """Two classical runs that start 1e-6 apart."""
    theta, p = classical.trajectory(np.array([1.0, 1.0 + delta]), np.zeros(2), K, n_kicks)
    n = np.arange(n_kicks + 1)
    split = int(np.argmax(np.abs(p[:, 0] - p[:, 1]) > 1.0))
    fig, ax = plt.subplots(figsize=(2.75, 2.0), layout="constrained")
    ax.plot(n, p[:, 0], "-o", ms=3, lw=1.4, color=CLASSICAL)
    ax.plot(n, p[:, 1], "--s", ms=3, lw=1.4, color=TEXT)
    ax.text(29.5, 1.0, r"start: angle $\theta = 1$", ha="right", va="bottom", fontsize=8.5, color=CLASSICAL)
    ax.text(29.5, 0.0, r"start: angle $\theta = 1 + 10^{-6}$", ha="right", va="top", fontsize=8.5, color=TEXT)
    ax.axvline(split, color=GRID, lw=1, ls=":")
    ax.text(split - 0.6, 0.97, "same path", transform=ax.get_xaxis_transform(), ha="right", va="top", fontsize=9)
    ax.text(split + 0.6, 0.97, "different", transform=ax.get_xaxis_transform(), ha="left", va="top", fontsize=9)
    ax.set_xlabel("kick number $n$")
    ax.set_ylabel("momentum $p$")
    ax.set_xlim(0, n_kicks)
    save(fig, "two_runs")
    return split


def fig_phase_plots():
    """K = 0.5: dots of one run lie on a curve. K = 5: one run fills the square."""
    fig, axes = plt.subplots(1, 2, figsize=(4.2, 1.78), layout="constrained")

    ax = axes[0]
    starts = np.linspace(-3.0, 3.0, 16)
    th, p = classical.trajectory(np.full(starts.size, np.pi), starts, 0.5, 500)
    ax.plot(th.ravel(), classical.wrap_centered(p).ravel(), ".", ms=0.8, color=FAINT, rasterized=True)
    th1, p1 = classical.trajectory(0.3, 2.35, 0.5, 500)  # a curve whose first dots spread out
    p1 = classical.wrap_centered(p1)
    ax.plot(th1, p1, ".", ms=1.6, color=CLASSICAL, rasterized=True)
    number_dots(ax, th1, p1)
    ax.set_title("chaos parameter $K = 0.5$\nregular motion", loc="left", fontsize=9)
    ax.set_ylabel("momentum $p$\n" + r"(mod $2\pi$)")
    torus_axes(ax)

    ax = axes[1]
    th2, p2 = classical.trajectory(0.6, 1.0, 5.0, 3000)  # first dots well apart
    p2 = classical.wrap_centered(p2)
    ax.plot(th2, p2, ".", ms=1.6, color=CLASSICAL, rasterized=True)
    number_dots(ax, th2, p2)
    ax.set_title("chaos parameter $K = 5$\nchaotic motion", loc="left", fontsize=9)
    torus_axes(ax)
    save(fig, "phase_plots")


def classical_p2(K, n_kicks, n_particles=20_000, seed=1):
    theta, p = classical.initial_ensemble(n_particles, sampling="random", rng=seed)
    out = np.empty(n_kicks + 1)
    out[0] = 0.0
    for n in range(1, n_kicks + 1):
        theta, p = classical.standard_map(theta, p, K)
        out[n] = np.mean(p**2)
    return out


def quantum_p2(K, hbar, n_kicks, N=4096):
    psi0 = quantum.momentum_eigenstate(N)
    return np.array([0.0] + [observables.mean_p2(s, hbar) for s in quantum.iterate(psi0, K, hbar, n_kicks)])


def fig_energy(K=5.0, hbar=0.5, n_kicks=150):
    """The main result: classical <p^2> grows linearly, quantum stops."""
    cl = classical_p2(K, n_kicks)
    qu = quantum_p2(K, hbar, n_kicks)
    n = np.arange(n_kicks + 1)
    # Izrailev's 25% rule: the first kick where the quantum value is 25% below the classical one
    t_break = int(np.argmax((n > 0) & (qu < 0.75 * cl)))
    fig, ax = plt.subplots(figsize=(3.05, 2.35), layout="constrained")
    ax.plot(n, cl, color=CLASSICAL, lw=2)
    ax.plot(n, qu, color=QUANTUM, lw=2)
    ax.axvline(t_break, color=GRID, lw=1, ls=":")
    ax.text(0.58 * n_kicks, 0.66 * cl[-1], "classical:\ngrows forever", ha="right", va="bottom", fontsize=9.5,
            color=TEXT)
    ax.text(0.98 * n_kicks, 0.015 * cl[-1], "quantum: stops", ha="right", va="bottom", fontsize=9.5, color=TEXT)
    ax.annotate(f"break time:\n~{t_break} kicks", xy=(t_break, qu[t_break]), xytext=(0.42 * n_kicks, 0.30 * cl[-1]),
                fontsize=9, color=TEXT, va="center",
                arrowprops=dict(arrowstyle="->", color="#555555", lw=0.8))
    ax.set_xlim(0, n_kicks)
    ax.set_ylim(0, cl[-1] * 1.08)
    ax.set_xlabel("kick number $n$")
    ax.set_ylabel(r"energy $\langle p^2\rangle$")
    save(fig, "energy")
    return t_break, cl, qu


def time_averaged_distribution(K, hbar, n_kicks, n_average, N=4096):
    """Quantum momentum distribution averaged over the last ``n_average`` kicks."""
    avg = np.zeros(N)
    for n, state in enumerate(quantum.iterate(quantum.momentum_eigenstate(N), K, hbar, n_kicks), start=1):
        if n > n_kicks - n_average:
            avg += np.abs(quantum.to_momentum(state)) ** 2 / n_average
    return np.fft.fftshift(quantum.integer_momenta(N)), np.fft.fftshift(avg)


def fig_distribution(ms, avg, K=5.0, hbar=0.5, n_kicks=5000):
    """Log-scale momentum distributions: quantum exponential, classical wide Gaussian."""
    m_tail = np.abs(ms[avg > 1e-14 * avg.max()]).max()
    xi, amp = observables.fit_averaged_localization_length(ms, avg, 5, m_tail)
    theta, p = classical.initial_ensemble(200_000, sampling="grid")
    for _ in range(n_kicks):
        theta, p = classical.standard_map(theta, p, K)
    width = 10
    edges = (np.arange(-61, 62) - 0.5) * width
    counts, _ = np.histogram(p / hbar, bins=edges)
    centers = 0.5 * (edges[1:] + edges[:-1])
    density = np.where(counts >= 10, counts / (p.size * width), np.nan)  # drop bins with too few particles

    fig, ax = plt.subplots(figsize=(3.05, 2.35), layout="constrained")
    show = np.abs(ms) <= 600
    ax.semilogy(ms[show], avg[show], color=QUANTUM, lw=0.9)
    x = np.abs(ms[show])
    ax.semilogy(ms[show], amp * (1 + 2 * x / xi) * np.exp(-2 * x / xi), "--", color=TEXT, lw=0.9)
    ax.semilogy(centers, density, color=CLASSICAL, lw=2, drawstyle="steps-mid")
    ax.text(380, 4e-3, "classical:\nwide", ha="center", va="bottom", fontsize=9.5, color=TEXT)
    m_arrow = -xi
    y_arrow = amp * (1 + 2 * abs(m_arrow) / xi) * np.exp(-2 * abs(m_arrow) / xi)
    ax.annotate("quantum:\nnarrow", xy=(m_arrow, y_arrow), xytext=(-590, 4e-3),
                fontsize=9.5, color=TEXT, va="bottom",
                arrowprops=dict(arrowstyle="->", color="#555555", lw=0.8))
    ax.set_xlim(-600, 600)
    ax.set_xticks([-400, -200, 0, 200, 400])
    ax.set_ylim(1e-12, 0.3)
    ax.set_yticks([1e-12, 1e-8, 1e-4, 1])
    ax.set_xlabel(r"momentum step $m$  ($L = m\hbar$)")
    ax.set_ylabel("probability")
    save(fig, "distribution")
    return xi


def anderson_time_average(L=301, W=1.6, seed=7):
    """1D Anderson model: random site energies, start on the middle site, infinite-time average."""
    rng = np.random.default_rng(seed)
    eps = rng.uniform(-W / 2, W / 2, L)
    H = np.diag(eps) - np.eye(L, k=1) - np.eye(L, k=-1)
    _, v = np.linalg.eigh(H)
    prob = (np.abs(v) ** 2) @ (np.abs(v[L // 2]) ** 2)  # sum_k |<x|k>|^2 |<k|0>|^2
    return np.arange(L) - L // 2, eps, prob


def fig_anderson(ms, avg, K=5.0, hbar=0.5, half_width=150):
    """Side by side: random site energies -> stuck in position; pseudo-random phases -> stuck in momentum."""
    x, eps, prob_x = anderson_time_average(L=2 * half_width + 1)
    keep = np.abs(ms) <= half_width
    m, prob_m = ms[keep], avg[keep]
    phase = np.mod(hbar * m.astype(float) ** 2 / 2 + np.pi, TWO_PI) - np.pi

    fig, axes = plt.subplots(2, 2, figsize=(4.6, 1.62), layout="constrained", height_ratios=(1, 2.1), sharex="col")
    for col, (sites, energy, prob, title, top, xlabel) in enumerate((
        (x, eps, prob_x, "Disordered crystal", "random\nenergy", r"position $x$ (site)"),
        (m, phase, prob_m, rf"Kicked rotor, $k/\hbar = {K / hbar:g}$", "phase\n" + r"$\hbar T m^2/2I$",
         r"momentum step $m$"),
    )):
        ax = axes[0, col]
        ax.vlines(sites, 0, energy, color="#999999", lw=0.6)
        ax.axhline(0, color="#999999", lw=0.5)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0)
        ax.set_title(title, loc="left")
        ax.set_ylabel(top, fontsize=8, color="#555555")
        ax = axes[1, col]
        ax.fill_between(sites, prob, color=CLASSICAL if col == 0 else QUANTUM, alpha=0.35, lw=0)
        ax.plot(sites, prob, color=CLASSICAL if col == 0 else QUANTUM, lw=1)
        ax.set_xlim(-half_width, half_width)
        ax.set_ylim(0, None)
        ax.set_xlabel(xlabel)
        start = "x" if col == 0 else "m"
        ax.text(0.05, 0.95, f"start: ${start} = 0$\nstays near 0", transform=ax.transAxes, ha="left", va="top",
                fontsize=8, color=TEXT)
    axes[1, 0].set_ylabel("probability")
    save(fig, "anderson")


def fig_cold_atoms():
    """Standing wave of light with atoms in it, switched on in short pulses."""
    fig, axes = plt.subplots(2, 1, figsize=(2.65, 2.2), layout="constrained", height_ratios=(1.15, 1))
    ax = axes[0]
    x = np.linspace(0, 3, 600)
    intensity = np.cos(np.pi * x) ** 2
    ax.fill_between(x, intensity, color="#d62728", alpha=0.18, lw=0)
    ax.plot(x, intensity, color="#d62728", lw=1)
    xa = np.array([0.3, 0.75, 1.15, 1.6, 2.05, 2.4, 2.8])
    ax.plot(xa, np.full(xa.size, 0.45), "o", ms=8, color=CLASSICAL)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("position $x$ along the laser beam")
    ax.set_title("atoms in a standing wave of light", loc="left", fontsize=9)
    ax = axes[1]
    t = np.linspace(0, 4.3, 3000)
    ax.plot(t, ((t % 1) < 0.06).astype(float), color="#d62728", lw=1.2)
    ax.set_yticks([0, 1], ["off", "on"])
    ax.set_xticks(range(5))
    ax.set_ylim(-0.15, 1.35)
    ax.set_xlabel("time (periods)")
    ax.set_title("light on in short pulses", loc="left", fontsize=9)
    save(fig, "cold_atoms")


def fig_floquet_states(K=5.0, hbar=0.5, N=1024, beta=0.2):
    """Backup: three eigenstates of the one-period operator U are localized in momentum.

    U is built column by column with the project's FFT step. The shift m -> m + beta
    breaks the mirror symmetry m -> -m, which otherwise pairs each state with its
    mirror image and gives two-humped states.
    """
    kick, _ = quantum.floquet_factors(N, K, hbar)
    m = quantum.integer_momenta(N)
    free = np.exp(-1j * hbar * (m + beta) ** 2 / 2)
    rows = quantum.to_momentum(quantum.floquet_step(quantum.to_angle(np.eye(N, dtype=complex)), kick, free))
    U = rows.T
    vals, vecs = np.linalg.eig(U)
    prob = np.abs(vecs) ** 2
    prob /= prob.sum(axis=0)
    centers = m[np.argmax(prob, axis=0)]
    far = prob[np.abs(m) > 400].sum(axis=0)
    order = np.argsort(m)
    fig, ax = plt.subplots(figsize=(3.05, 2.35), layout="constrained")
    chosen = []
    for target, color in ((-120, CLASSICAL), (0, QUANTUM), (120, "#7b3294")):
        cand = np.flatnonzero((np.abs(centers - target) <= 8) & (far < 1e-8))
        spread = np.sqrt(((m[:, None] - centers[cand][None, :]) ** 2 * prob[:, cand]).sum(axis=0))
        best = cand[np.argmin(spread)]
        chosen.append(best)
        ax.semilogy(m[order], prob[order, best], color=color, lw=0.8)
    ax.set_xlim(-300, 300)
    ax.set_xticks([-200, -100, 0, 100, 200])
    ax.set_ylim(1e-12, 1)
    ax.set_yticks([1e-12, 1e-8, 1e-4, 1])
    ax.set_xlabel(r"momentum $m$")
    ax.set_ylabel("probability")
    unitarity = np.abs(U.conj().T @ U - np.eye(N)).max()
    residual = max(np.linalg.norm(U @ vecs[:, c] - vals[c] * vecs[:, c]) for c in chosen)
    save(fig, "floquet_states")
    return centers[chosen], unitarity, residual


def load_experiment_07():
    """Experiment 07 as a module (its file name starts with a digit, so it can't be imported by name)."""
    spec = importlib.util.spec_from_file_location("exp07", REPO_ROOT / "experiments" / "07_bonus_xi_scaling.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fig_xi_scaling(K=5.0):
    """xi against the kick strength in units of hbar, k/hbar = K/hbar_eff.

    Uses experiment 07's scan at K = 5 (41 values of hbar_eff from 0.2 to 1), so
    the points are the ones in the report's scaling figure.
    """
    exp07 = load_experiment_07()
    D = float(exp07.classical_D([K], exp07.N_PARTICLES, exp07.D_WINDOW)[0][0])
    runs = exp07.good([exp07.localization_run(K, float(h), D) for h in exp07.HBAR_SCAN])
    hbar = np.array([run["hbar"] for run in runs])
    xi = np.array([run["xi"] for run in runs])
    k_over_hbar = K / hbar

    fig, ax = plt.subplots(figsize=(3.05, 2.35), layout="constrained")
    x = np.geomspace(4.5, 27, 100)
    ax.loglog(x, 0.5 * x**2, "--", color=TEXT, lw=1)
    ax.loglog(k_over_hbar, xi, "o", ms=3.5, color=QUANTUM, mec="white", mew=0.4)
    mark = int(np.argmin(np.abs(hbar - 0.5)))
    ax.plot(k_over_hbar[mark], xi[mark], "o", ms=9, mfc="none", mec=TEXT, mew=1)
    ax.annotate("slides 4, 5", xy=(k_over_hbar[mark], xi[mark]),
                xytext=(10.8, 17), fontsize=8.5, color=TEXT,
                arrowprops=dict(arrowstyle="->", color="#555555", lw=0.8))
    ax.text(6.3, 0.5 * 6.3**2 * 1.9, r"$\frac{1}{2}\,(k/\hbar)^2$", fontsize=10, color=TEXT, ha="right")
    ax.text(4.8, 330, f"dots: simulation, $K = {K:g}$", fontsize=8.5, color=TEXT, ha="left", va="center")
    ax.set_xlim(4.5, 27)
    ax.set_ylim(8, 500)
    ax.set_xticks([5, 10, 20], ["5", "10", "20"])
    ax.set_xticks([], minor=True)
    ax.set_yticks([10, 30, 100, 300], ["10", "30", "100", "300"])
    ax.set_yticks([], minor=True)
    ax.set_xlabel(r"kick strength in units of $\hbar$:  $k/\hbar$")
    ax.set_ylabel(r"localization length $\xi$")
    ratio = xi / (0.5 * k_over_hbar**2)
    save(fig, "xi_scaling")
    return D, xi.max(), xi.min(), float(np.median(ratio)), float(ratio.min()), float(ratio.max()), xi[mark]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.parse_args(argv)
    OUT.mkdir(exist_ok=True)
    apply_style()
    split = fig_two_runs()
    print(f"two runs 1e-6 apart: |p difference| first exceeds 1 at kick {split}")
    fig_phase_plots()
    t_break, cl, qu = fig_energy()
    print(f"energy, K = 5, hbar = 0.5: break time (25% rule) = {t_break} kicks;"
          f" after 150 kicks classical {cl[-1]:.0f}, quantum {qu[-1]:.0f} (K^2 n/2 = {12.5 * 150:.0f})")
    ms, avg = time_averaged_distribution(5.0, 0.5, 5000, 2500)
    xi = fig_distribution(ms, avg)
    print(f"distribution: xi fitted to the average over kicks 2500-5000 = {xi:.1f}")
    fig_anderson(ms, avg)
    fig_cold_atoms()
    centers, unitarity, residual = fig_floquet_states()
    print(f"Floquet states centered at m = {list(centers)}; U unitary to {unitarity:.1e}; residual {residual:.1e}")
    D, xi_max, xi_min, median, low, high, xi_half = fig_xi_scaling()
    print(f"xi scaling (experiment 07's scan, K = 5, D = {D:.2f}): xi from {xi_max:.0f} down to {xi_min:.1f};"
          f" xi / (k/hbar)^2/2 has median {median:.2f}, range {low:.2f} to {high:.2f}; xi = {xi_half:.1f} at hbar_eff = 0.5")
    print(f"Wrote 8 figures to {OUT.relative_to(REPO_ROOT)}/")


if __name__ == "__main__":
    main()
