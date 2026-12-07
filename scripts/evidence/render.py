"""Publication-format exports of explicitly qualified capacity observations."""
from pathlib import Path


def figures(bundle, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "svg.hashsalt": "ed2-capacity-v1",
                         "pdf.fonttype": 42})
    out = Path(out)
    created = []

    def save(fig, name, title):
        fig.tight_layout()
        for suffix in ("pdf", "svg", "png"):
            path = out / (name + "." + suffix)
            metadata = {"Title": title}
            if suffix == "pdf":
                metadata.update(CreationDate=None, ModDate=None, Creator="ED2 evidence pipeline")
            elif suffix == "svg":
                metadata.update(Date=None, Creator="ED2 evidence pipeline")
            fig.savefig(str(path), dpi=160, metadata=metadata, bbox_inches="tight")
            created.append(path.name)
        plt.close(fig)

    lex = [r for r in bundle["lex_cases"] if r["stage"] == "hx"]
    if lex:
        x = [r["length"] for r in lex]
        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        ax.semilogy(x, [r["raw_dimension"] for r in lex], "o-", label="Raw retained product space")
        ax.semilogy(x, [r["dimension"] for r in lex], "s-", label="Constructed symmetry basis")
        ax.set(xlabel="Cubic side length L", ylabel="Dimension",
               title="Recorded basis construction: cubic m = 3")
        ax.set_xticks(x)
        ax.legend()
        ax.grid(alpha=0.25)
        save(fig, "lex_dimensions", "Recorded lex dimensions; no eigensolve")

        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        ax.plot(x, [r["peak_rss_bytes"] / 1024.0 ** 3 for r in lex], "o-",
                label="Whole Hx child: peak RSS")
        ax.plot(x, [r["table_bytes"] / 1024.0 ** 3 for r in lex], "s--",
                label="Resident lex table payload")
        ax.set(xlabel="Cubic side length L", ylabel="Memory (GiB)",
               title="Recorded memory: distinct RSS and array payload")
        ax.set_xticks(x)
        ax.set_ylim(bottom=0)
        ax.legend()
        ax.grid(alpha=0.25)
        save(fig, "lex_memory", "Lex capacity memory; payload is included in process RSS")

        fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.0))
        axes[0].semilogy(x, [r["basis_seconds"] for r in lex], "o-", label="Basis, including group setup")
        axes[0].semilogy(x, [r["cache_seconds"] for r in lex], "s-", label="Cache construction")
        axes[0].set(xlabel="Cubic side length L", ylabel="Stage wall time (s)",
                    title="Stages within the same Hx child")
        axes[0].legend(fontsize=8)
        axes[1].semilogy(x, [r["hx_seconds"] * 1000 for r in lex], "o-", color="#6b4c9a")
        axes[1].set(xlabel="Cubic side length L", ylabel="Median block time per Hx (ms)",
                    title="Short-block Hx diagnostics")
        for ax in axes:
            ax.set_xticks(x)
            ax.grid(alpha=0.25)
        fig.suptitle("Recorded diagnostic timings from one campaign", fontsize=11)
        save(fig, "lex_diagnostic_timings", "Single-run diagnostic timings; no speedup or confidence interval")

    spin, synthetic = bundle["spin_capacity"], bundle["synthetic_capacity"]
    if spin or synthetic:
        fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.1))
        ymax = 1.1 * max(r["peak_rss_bytes"] / 1024.0 ** 3 for r in spin + synthetic)
        if spin:
            rows = sorted(spin, key=lambda r: r["dimension"])
            axes[0].semilogx([r["dimension"] for r in rows],
                            [r["peak_rss_bytes"] / 1024.0 ** 3 for r in rows], "o-")
            axes[0].set(title=r"Diagonal spin model $H=-S_1^z$" + "\nCompleted conventional Lanczos")
        if synthetic:
            for width in sorted({r["row_width"] for r in synthetic}):
                rows = sorted([r for r in synthetic if r["row_width"] == width],
                              key=lambda r: r["dimension"])
                axes[1].semilogx([r["dimension"] for r in rows],
                                [r["peak_rss_bytes"] / 1024.0 ** 3 for r in rows], "s-",
                                label="CSR width %d" % width)
            axes[1].set(title="Synthetic CSR actions\nNo eigensolver")
            axes[1].legend()
        for ax in axes:
            ax.axvline(2147483647, color="0.45", linestyle=":", linewidth=1)
            ax.set(xlabel="Retained dimension D", ylabel="Child peak RSS (GiB)", ylim=(0, ymax))
            ax.grid(alpha=0.25)
        save(fig, "capacity_memory", "Separate diagonal-spin and synthetic-CSR capacity fixtures")
    return {"matplotlib_version": matplotlib.__version__, "files": created}
