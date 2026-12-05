"""Generate publication-quality figures for Sinharay et al. (2026) critical analysis."""

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
from matplotlib.lines import Line2D
import numpy as np

# ---------------------------------------------------------------------------
# Shared styling and palette (matching modulation_of_the_hbv_hla_class_i_immunopeptidome_by_tapbpr.tex)
# ---------------------------------------------------------------------------
NAVY = "#1B365D"
SLATE = "#4A5568"
LIGHT_BORDER = "#CBD5E0"
TEAL = "#0D9488"
AMBER = "#D97706"
AMBER_DARK = "#B45309"
CRIMSON = "#C53030"
GRAY_EMPTY = "#94A3B8"

PROTEIN_COLORS = {
    "HBsAg": TEAL,
    "Pol": NAVY,
    "HBcAg": AMBER,
    "HBx": GRAY_EMPTY,
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Noto Sans", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.edgecolor": LIGHT_BORDER,
    "mathtext.fontset": "dejavusans",
    "text.color": "#1A202C",
    "axes.labelcolor": "#1A202C",
    "xtick.color": SLATE,
    "ytick.color": "#1A202C",
})

OUT_DIR = Path(__file__).resolve().parent.parent / "figures"


def save_fig(fig: plt.Figure, stem: str) -> None:
    """Save a figure as both vector PDF and 300 DPI PNG."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        kwargs = {"bbox_inches": "tight", "pad_inches": 0.18, "facecolor": "white"}
        if ext == "png":
            kwargs["dpi"] = 300
        fig.savefig(OUT_DIR / f"{stem}.{ext}", **kwargs)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 1: MHC Class I Antigen Processing Pathway Schematic (Section 1)
# ---------------------------------------------------------------------------
def make_fig1() -> None:
    fig, ax = plt.subplots(figsize=(11.8, 4.45))
    ax.set_xlim(0, 12.2)
    ax.set_ylim(0, 4.65)
    ax.axis("off")

    # Title
    ax.text(
        0.18, 4.46,
        "MHC Class I Antigen Processing Pathway and Sequential Repertoire Filtering",
        fontsize=13, fontweight="bold", color=NAVY, ha="left", va="top",
    )
    ax.text(
        0.18, 4.15,
        "Five intracellular checkpoints progressively narrow viral protein fragments into the surface pMHC-I immunopeptidome",
        fontsize=8.8, color=SLATE, ha="left", va="top",
    )

    # Subcellular compartment backdrops (zorder=0)
    compartments = [
        # x, y, w, h, label, facecolor, edgecolor, ls, label_color
        (0.18, 0.78, 1.88, 3.08, "CYTOSOL", "#F1F5F9", "#CBD5E0", "-", SLATE),
        (2.16, 0.78, 1.88, 3.08, "ER MEMBRANE", "#E2E8F0", "#94A3B8", "--", SLATE),
        (4.14, 0.78, 5.86, 3.08, "ER LUMEN & cis-GOLGI", "#EFF6FF", "#BFDBFE", "-", NAVY),
        (10.10, 0.78, 1.92, 3.08, "PLASMA MEMBRANE", "#F0FDFA", "#99F6E4", "-", TEAL),
    ]
    for x, y, w, h, label, fc, ec, ls, lc in compartments:
        bg = FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.14",
            facecolor=fc, edgecolor=ec, linewidth=1.1, linestyle=ls, zorder=0,
        )
        ax.add_patch(bg)
        ax.text(
            x + w / 2, y + h - 0.14, label,
            fontsize=7.6, fontweight="bold", color=lc,
            ha="center", va="top", zorder=1,
        )

    # Six sequential nodes
    nodes = [
        {
            "xc": 1.12, "title": "Proteasome", "sub": "& Immunoproteasome",
            "badge": "1", "badge_col": NAVY,
            "fc": "white", "ec": NAVY, "lw": 1.4,
            "const_title": "C-terminus cleavage", "const_sub": "(8–16 aa fragments)",
            "const_fc": "white", "const_ec": "#94A3B8",
        },
        {
            "xc": 3.10, "title": "TAP", "sub": "TAP1/TAP2 ABC",
            "badge": "2", "badge_col": NAVY,
            "fc": "white", "ec": NAVY, "lw": 1.4,
            "const_title": "Transport motif", "const_sub": "(N/C-term selectivity)",
            "const_fc": "white", "const_ec": "#94A3B8",
        },
        {
            "xc": 5.08, "title": "ERAP1/2", "sub": "ER Aminopeptidases",
            "badge": "3", "badge_col": NAVY,
            "fc": "white", "ec": NAVY, "lw": 1.4,
            "const_title": "8–11mer length", "const_sub": "(N-terminal trimming)",
            "const_fc": "white", "const_ec": "#94A3B8",
        },
        {
            "xc": 7.06, "title": "PLC / Tapasin", "sub": "ERp57 · Calreticulin",
            "badge": "4", "badge_col": NAVY,
            "fc": "white", "ec": NAVY, "lw": 1.4,
            "const_title": "Binding affinity", "const_sub": "(Anchor & kinetic check)",
            "const_fc": "white", "const_ec": "#94A3B8",
        },
        {
            "xc": 9.04, "title": "TAPBPR / UGGT1", "sub": "PLC-independent editor",
            "badge": "5", "badge_col": NAVY,
            "fc": "#DBEAFE", "ec": NAVY, "lw": 2.1,
            "const_title": "F-pocket / loop editing", "const_sub": "(K22–D35 loop QC)",
            "const_fc": "#EFF6FF", "const_ec": NAVY,
        },
        {
            "xc": 11.06, "title": "Surface pMHC-I", "sub": r"$\mathrm{CD8}^{+}$ T-cell recognition",
            "badge": "CHECK", "badge_col": TEAL,
            "fc": "#CCFBF1", "ec": TEAL, "lw": 1.9,
            "const_title": "Curated repertoire", "const_sub": "(Stable viral pMHC-I)",
            "const_fc": "#F0FDFA", "const_ec": TEAL,
        },
    ]

    node_w = 1.50
    node_h = 0.82
    node_yc = 2.32
    node_y0 = node_yc - node_h / 2

    const_w = 1.66
    const_h = 0.56
    const_yc = 1.22
    const_y0 = const_yc - const_h / 2

    for nd in nodes:
        x0 = nd["xc"] - node_w / 2
        box = FancyBboxPatch(
            (x0, node_y0), node_w, node_h,
            boxstyle="round,pad=0.04,rounding_size=0.12",
            facecolor=nd["fc"], edgecolor=nd["ec"], linewidth=nd["lw"], zorder=3,
        )
        ax.add_patch(box)

        # Top-left badge circle
        badge_r = 0.14
        bx = x0 + 0.10
        by = node_y0 + node_h - 0.04
        badge = Circle((bx, by), radius=badge_r, facecolor=nd["badge_col"], edgecolor="white", linewidth=1.2, zorder=5)
        ax.add_patch(badge)
        if nd["badge"] == "CHECK":
            # Crisp vector checkmark (avoids missing Unicode glyph in Noto Sans)
            ax.plot(
                [bx - 0.06, bx - 0.015, bx + 0.065],
                [by - 0.005, by - 0.055, by + 0.055],
                color="white", linewidth=2.0, solid_capstyle="round", solid_joinstyle="round", zorder=6,
            )
        else:
            ax.text(bx, by, nd["badge"], fontsize=7.8, fontweight="bold", color="white", ha="center", va="center", zorder=6)

        # Node title and subtitle
        ax.text(
            nd["xc"], node_yc + 0.12, nd["title"],
            fontsize=9.0, fontweight="bold", color=NAVY if nd["badge"] != "CHECK" else "#115E59",
            ha="center", va="center", zorder=4,
        )
        ax.text(
            nd["xc"], node_yc - 0.15, nd["sub"],
            fontsize=7.3, color=SLATE, ha="center", va="center", zorder=4,
        )

        # Short vertical connector down to constraint pill
        ax.plot(
            [nd["xc"], nd["xc"]],
            [node_y0 - 0.04, const_y0 + const_h + 0.04],
            color=nd["const_ec"], linewidth=1.3, zorder=2,
        )
        # Small downward dot/tick at constraint box top
        ax.scatter([nd["xc"]], [const_y0 + const_h + 0.05], s=14, color=nd["const_ec"], zorder=3)

        # Constraint pill box
        cx0 = nd["xc"] - const_w / 2
        cbox = FancyBboxPatch(
            (cx0, const_y0), const_w, const_h,
            boxstyle="round,pad=0.03,rounding_size=0.10",
            facecolor=nd["const_fc"], edgecolor=nd["const_ec"], linewidth=1.1, zorder=3,
        )
        ax.add_patch(cbox)
        ax.text(
            nd["xc"], const_yc + 0.10, nd["const_title"],
            fontsize=7.4, fontweight="bold", color=NAVY if nd["badge"] != "CHECK" else "#0F766E",
            ha="center", va="center", zorder=4,
        )
        ax.text(
            nd["xc"], const_yc - 0.12, nd["const_sub"],
            fontsize=7.0, color=SLATE, ha="center", va="center", zorder=4,
        )

    # Sequential arrows connecting nodes edge-to-edge (pad=0.04 adds ~0.04 to box edges)
    pad_margin = 0.05
    for i in range(len(nodes) - 1):
        x_start = nodes[i]["xc"] + node_w / 2 + pad_margin
        x_end = nodes[i + 1]["xc"] - node_w / 2 - pad_margin
        arr = FancyArrowPatch(
            (x_start, node_yc), (x_end, node_yc),
            arrowstyle="-|>,head_length=5.5,head_width=3.2",
            color=NAVY, linewidth=1.7, zorder=4,
        )
        ax.add_patch(arr)

    # UGGT1 recycling loop arrow arcing cleanly above Node 5 back to Node 4
    # Top of nodes is node_y0 + node_h + 0.04 = 2.84; compartment top label is at ~3.61
    arc = FancyArrowPatch(
        (nodes[4]["xc"] - 0.12, node_y0 + node_h + 0.06),
        (nodes[3]["xc"] + 0.12, node_y0 + node_h + 0.06),
        connectionstyle="arc3,rad=0.42",
        arrowstyle="-|>,head_length=5.0,head_width=2.8",
        color=AMBER, linewidth=1.5, linestyle="--", zorder=4,
    )
    ax.add_patch(arc)
    ax.text(
        (nodes[3]["xc"] + nodes[4]["xc"]) / 2, 3.24,
        "UGGT1 reglucosylation & recycling",
        fontsize=7.4, fontweight="bold", color=AMBER_DARK,
        ha="center", va="center", zorder=5,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#FCD34D", linewidth=0.9),
    )

    # Bottom repertoire-filtering summary bar
    y_bar = 0.36
    ax.text(
        0.22, y_bar, "Intracellular viral proteome",
        fontsize=8.2, fontweight="bold", color=SLATE, ha="left", va="center",
    )
    ax.text(
        11.98, y_bar, "Surface immunopeptidome",
        fontsize=8.2, fontweight="bold", color=TEAL, ha="right", va="center",
    )
    prog_arr = FancyArrowPatch(
        (2.45, y_bar), (9.65, y_bar),
        arrowstyle="-|>,head_length=5.5,head_width=3.2",
        color=SLATE, linewidth=1.3, zorder=2,
    )
    ax.add_patch(prog_arr)
    ax.text(
        6.05, y_bar,
        "5 sequential filtering bottlenecks narrow the peptide repertoire",
        fontsize=7.9, style="italic", color=SLATE, ha="center", va="center", zorder=3,
        bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor="#E2E8F0", linewidth=0.8),
    )

    save_fig(fig, "fig1_mhc1_pathway")


# ---------------------------------------------------------------------------
# Figure 2: HLA & HBV Protein Distribution (Section 2)
# ---------------------------------------------------------------------------
def make_fig2() -> None:
    # Exact verified counts from Sinharay et al. (2026) Tables 1 & 2 (PMC13473161)
    # Ordered top-to-bottom in final plot (so reverse for y=0 at bottom)
    data = [
        {
            "allele": "HLA-A*02:01", "group": "Table 1",
            "known": {"HBsAg": 4, "Pol": 2, "HBcAg": 1},
            "novel_wt": {"Pol": 1},
            "novel_ko": {},
        },
        {
            "allele": "HLA-B*08:01", "group": "Table 1",
            "known": {},
            "novel_wt": {"HBsAg": 2, "HBcAg": 1},
            "novel_ko": {},
        },
        {
            "allele": "HLA-B*35:01", "group": "Table 1",
            "known": {"HBsAg": 1},
            "novel_wt": {"HBsAg": 4, "Pol": 3},
            "novel_ko": {},
        },
        {
            "allele": "HLA-C*06:02", "group": "Table 1",
            "known": {},
            "novel_wt": {"HBsAg": 1, "Pol": 3, "HBcAg": 1},
            "novel_ko": {},
        },
        {
            "allele": "HLA-A*68:02", "group": "Table 2",
            "known": {},
            "novel_wt": {"Pol": 3},
            "novel_ko": {"Pol": 1},
        },
        {
            "allele": "HLA-B*15:03", "group": "Table 2",
            "known": {},
            "novel_wt": {"Pol": 5},
            "novel_ko": {"Pol": 1, "HBcAg": 1},
        },
        {
            "allele": "HLA-C*12:03", "group": "Table 2",
            "known": {},
            "novel_wt": {"HBsAg": 1, "Pol": 1, "HBcAg": 1},
            "novel_ko": {"HBsAg": 1},
        },
    ]

    # Put Table 1 at top, slightly more gap before Table 2
    y_positions = [6.4, 5.4, 4.4, 3.4, 1.82, 0.82, -0.18]
    bar_h = 0.60
    prot_order = ["HBsAg", "Pol", "HBcAg"]

    fig, ax = plt.subplots(figsize=(9.8, 5.6))

    # Reference highlight band behind HLA-A*02:01
    ax.axhspan(y_positions[0] - 0.42, y_positions[0] + 0.42, color="#F1F5F9", zorder=0)

    # Subtle vertical grid
    for gx in [-6, -4, -2, 2, 4, 6]:
        ax.axvline(gx, color="#E2E8F0", linewidth=0.8, zorder=0)
    ax.axvline(0, color=NAVY, linewidth=1.4, zorder=4)

    # Group divider between Table 1 and Table 2
    y_div = (y_positions[3] + y_positions[4]) / 2
    ax.axhline(y_div, color="#94A3B8", linestyle="--", linewidth=1.0, zorder=1)
    ax.text(
        8.95, y_div + 0.16, "Table 1: Single-HLA HeLa",
        fontsize=7.8, fontweight="bold", color=SLATE, ha="right", va="bottom",
    )
    ax.text(
        8.95, y_div - 0.16, "Table 2: Endogenous HeLa (WT & TAPBPR KO)",
        fontsize=7.8, fontweight="bold", color=SLATE, ha="right", va="top",
    )

    for row, y in zip(data, y_positions):
        # Left side: Previously Known in IEDB (stack leftward from 0)
        left_cursor = 0.0
        known_total = sum(row["known"].values())
        for prot in prot_order:
            val = row["known"].get(prot, 0)
            if val > 0:
                ax.barh(
                    y, -val, left=left_cursor, height=bar_h,
                    color=PROTEIN_COLORS[prot], alpha=0.72,
                    edgecolor="white", linewidth=1.1, zorder=3,
                )
                ax.text(
                    left_cursor - val / 2, y, str(val),
                    fontsize=8.5, fontweight="bold", color="white",
                    ha="center", va="center", zorder=5,
                )
                left_cursor -= val
        if known_total > 0:
            ax.text(
                left_cursor - 0.22, y, str(known_total),
                fontsize=9.0, fontweight="bold", color=NAVY,
                ha="right", va="center", zorder=5,
            )

        # Right side: Newly Identified (WT/Single-HLA first, then KO-only hatched)
        right_cursor = 0.0
        novel_total = sum(row["novel_wt"].values()) + sum(row["novel_ko"].values())
        for prot in prot_order:
            val = row["novel_wt"].get(prot, 0)
            if val > 0:
                ax.barh(
                    y, val, left=right_cursor, height=bar_h,
                    color=PROTEIN_COLORS[prot], alpha=1.0,
                    edgecolor="white", linewidth=1.1, zorder=3,
                )
                ax.text(
                    right_cursor + val / 2, y, str(val),
                    fontsize=8.5, fontweight="bold", color="white",
                    ha="center", va="center", zorder=5,
                )
                right_cursor += val
        for prot in prot_order:
            val = row["novel_ko"].get(prot, 0)
            if val > 0:
                ax.barh(
                    y, val, left=right_cursor, height=bar_h,
                    color=PROTEIN_COLORS[prot], alpha=1.0,
                    hatch="///", edgecolor="white", linewidth=1.1, zorder=3,
                )
                ax.text(
                    right_cursor + val / 2, y, str(val),
                    fontsize=8.5, fontweight="bold", color="white",
                    ha="center", va="center", zorder=5,
                    bbox=dict(boxstyle="round,pad=0.10", facecolor=PROTEIN_COLORS[prot], edgecolor="none", alpha=0.88),
                )
                right_cursor += val
        if novel_total > 0:
            ax.text(
                right_cursor + 0.22, y, str(novel_total),
                fontsize=9.0, fontweight="bold", color=NAVY,
                ha="left", va="center", zorder=5,
            )

    # Callout annotations in empty x < 0 whitespace
    ax.text(
        -0.45, y_positions[1],
        "HLA-A*02:01 control:\n7/8 (88%) known in IEDB",
        fontsize=8.0, fontweight="bold", color=SLATE, ha="right", va="center",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#CBD5E0", linewidth=0.9),
    )
    ax.text(
        -4.4, 0.82,
        "6 under-studied allotypes:\n30/31 (97%) newly identified\nfor these HLA molecules",
        fontsize=8.6, fontweight="bold", color=NAVY, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#EFF6FF", edgecolor="#93C5FD", linewidth=1.1),
    )

    # Directional headers above bars (using mathtext arrows so no missing-glyph warnings)
    ax.text(
        -0.35, 7.12, r"$\leftarrow$  Previously Known in IEDB (for HLA)",
        fontsize=9.4, fontweight="bold", color=SLATE, ha="right", va="bottom",
    )
    ax.text(
        0.35, 7.12, r"Newly Identified for HLA  $\rightarrow$",
        fontsize=9.4, fontweight="bold", color=NAVY, ha="left", va="bottom",
    )

    # Axes formatting
    ax.set_yticks(y_positions)
    ax.set_yticklabels([r["allele"] for r in data], fontsize=9.5, fontweight="bold")
    ax.set_xlim(-8.8, 9.2)
    ax.set_ylim(-0.75, 7.55)

    xticks = [-8, -6, -4, -2, 0, 2, 4, 6, 8]
    ax.set_xticks(xticks)
    ax.set_xticklabels([str(abs(x)) for x in xticks], fontsize=8.8)
    ax.set_xlabel("Number of eluted HBV-derived peptides", fontsize=9.5, fontweight="bold", labelpad=8)

    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=8)

    # Title & subtitle
    fig.suptitle(
        "HBV Epitope Expansion Beyond HLA-A*02:01 Across Six Under-Studied HLA Allotypes",
        fontsize=12.5, fontweight="bold", color=NAVY, x=0.52, y=1.00,
    )
    ax.set_title(
        "Exact peptide counts by source protein and IEDB novelty status (Sinharay et al., 2026, Tables 1 & 2)",
        fontsize=9.0, color=SLATE, pad=22,
    )

    # Legend below x-axis
    legend_handles = [
        mpatches.Patch(facecolor=PROTEIN_COLORS["HBsAg"], edgecolor="white", label="HBsAg (n = 14)"),
        mpatches.Patch(facecolor=PROTEIN_COLORS["Pol"], edgecolor="white", label="Pol (n = 20)"),
        mpatches.Patch(facecolor=PROTEIN_COLORS["HBcAg"], edgecolor="white", label="HBcAg (n = 5)"),
        mpatches.Patch(facecolor="#F8FAFC", edgecolor=GRAY_EMPTY, linestyle="--", linewidth=1.1, label="HBx (n = 0)"),
        mpatches.Patch(facecolor="#64748B", edgecolor="white", hatch="///", label="TAPBPR KO-only (n = 4)"),
    ]
    ax.legend(
        handles=legend_handles, loc="upper center", bbox_to_anchor=(0.5, -0.15),
        ncol=5, frameon=False, fontsize=8.4, handlelength=1.6, columnspacing=1.3,
    )

    # Footnote
    fig.text(
        0.52, -0.055,
        "Note: 'Newly Identified for HLA' combines de novo peptides absent from IEDB (n = 22) and known sequences newly assigned to that HLA allotype (n = 9); total = 39 peptide–HLA pairs.",
        fontsize=7.6, color=SLATE, ha="center", va="top", style="italic",
    )

    save_fig(fig, "fig2_hla_hbv_distribution")


# ---------------------------------------------------------------------------
# Figure 3: Affinity vs. TAPBPR-Sensitivity Comparison (Section 4)
# ---------------------------------------------------------------------------
def make_fig3() -> None:
    # Ordered top-to-bottom from strongest predicted affinity to weakest
    peptides = [
        {
            "seq": "FTFSPTYKA",
            "meta": "(Pol · 9-mer)",
            "ic50": 5.35,
            "ic50_str": "5.35 nM",
            "rank_note": "#1 strongest",
            "wt_status": "Undetectable",
            "phenotype": "Excluded by TAPBPR",
            "assay": "Minimal surface loading",
            "color": CRIMSON,
            "bg": "#FFF5F5",
            "arrow_lbl": "Abolished",
            "kind": "excluded",
        },
        {
            "seq": "FTAVTNFLL",
            "meta": "(Pol · 9-mer)",
            "ic50": 6.50,
            "ic50_str": "6.50 nM",
            "rank_note": "",
            "wt_status": "Maintained",
            "phenotype": "TAPBPR-independent",
            "assay": "Efficiently loaded by TAPBPR",
            "color": TEAL,
            "bg": "#F0FDFA",
            "arrow_lbl": "Unchanged",
            "kind": "independent",
        },
        {
            "seq": "DVSAAFYHL",
            "meta": "(Pol · 9-mer)",
            "ic50": 16.50,
            "ic50_str": "16.5 nM",
            "rank_note": "",
            "wt_status": "Reduced abundance",
            "phenotype": "Restricted by TAPBPR",
            "assay": "Blocked via K22–D35 loop",
            "color": AMBER,
            "bg": "#FFFBEB",
            "arrow_lbl": "Attenuated",
            "kind": "restricted",
        },
    ]

    y_coords = [2.0, 1.0, 0.0]

    fig, (ax_l, ax_r) = plt.subplots(
        1, 2, figsize=(10.2, 4.45),
        gridspec_kw={"width_ratios": [1.08, 1.45], "wspace": 0.06},
    )
    fig.subplots_adjust(top=0.77, bottom=0.16, left=0.15, right=0.98)

    # Shared row separator lines and subtle row tinting
    for y, p in zip(y_coords, peptides):
        for ax in (ax_l, ax_r):
            ax.axhspan(y - 0.42, y + 0.42, color=p["bg"], alpha=0.55, zorder=0)
            if y > 0:
                ax.axhline(y - 0.5, color="#E2E8F0", linewidth=0.9, zorder=1)

    # ---- Left Panel (A): Predicted NetMHCpan IC50 ----
    ax_l.set_facecolor("#F8FAFC")
    for gx in [5, 10, 15, 20]:
        ax_l.axvline(gx, color="#E2E8F0", linewidth=0.8, zorder=1)

    for y, p in zip(y_coords, peptides):
        # Lollipop stem
        ax_l.plot([0, p["ic50"]], [y, y], color=p["color"], linewidth=3.8, solid_capstyle="round", zorder=3)
        # Lollipop dot
        ax_l.scatter([p["ic50"]], [y], s=140, color=p["color"], edgecolor="white", linewidth=1.6, zorder=4)
        # Value label
        lbl_x = p["ic50"] + 0.85
        ax_l.text(
            lbl_x, y + (0.06 if p["rank_note"] else 0.0), p["ic50_str"],
            fontsize=9.2, fontweight="bold", color=p["color"], va="center", ha="left", zorder=5,
        )
        if p["rank_note"]:
            ax_l.text(
                lbl_x, y - 0.17, p["rank_note"],
                fontsize=7.6, fontweight="bold", color=CRIMSON, va="center", ha="left", zorder=5,
            )

    # Strong binder badge in top-right of Panel A (clear of 5.35 nM label)
    ax_l.text(
        26.2, 2.36,
        "Strong binder threshold: < 50 nM\n(all three are strong binders)",
        fontsize=7.5, color="#0F766E", fontweight="bold", ha="right", va="top",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#CCFBF1", edgecolor=TEAL, linewidth=0.9),
        zorder=5,
    )

    ax_l.set_xlim(0, 27.0)
    ax_l.set_ylim(-0.52, 2.62)
    ax_l.set_xticks([0, 5, 10, 15, 20, 25])
    ax_l.set_yticks(y_coords)
    ax_l.set_yticklabels(["" for _ in peptides])  # Custom monospace + meta labels below
    for y, p in zip(y_coords, peptides):
        ax_l.text(
            -0.85, y + 0.09, p["seq"],
            fontsize=9.6, fontweight="bold", family="DejaVu Sans Mono",
            color="#1A202C", ha="right", va="center",
        )
        ax_l.text(
            -0.85, y - 0.16, p["meta"],
            fontsize=7.8, color=SLATE, ha="right", va="center",
        )

    ax_l.set_xlabel(
        r"Predicted NetMHCpan $\mathrm{IC}_{50}$ (nM)   [$\leftarrow$ stronger affinity]",
        fontsize=8.8, fontweight="bold", labelpad=8,
    )
    ax_l.set_title("A. Predicted HLA-A*68:02 Affinity", fontsize=10.0, fontweight="bold", color=NAVY, loc="left", pad=10)
    for spine in ("top", "right"):
        ax_l.spines[spine].set_visible(False)
    ax_l.tick_params(axis="y", length=0)

    # ---- Right Panel (B): Experimental Presentation (TAPBPR KO vs WT) ----
    ax_r.set_xlim(0, 1.20)
    ax_r.set_ylim(-0.52, 2.62)
    ax_r.axis("off")
    ax_r.set_title(
        r"B. Experimental Presentation ($\mathrm{TAPBPR}^{\mathrm{KO}}$ vs. $\mathrm{TAPBPR}^{\mathrm{WT}}$)",
        fontsize=10.0, fontweight="bold", color=NAVY, loc="left", pad=10,
    )

    x_ko = 0.12
    x_wt = 0.41
    x_badge = 0.61

    # Column headers
    ax_r.text(x_ko, 2.48, r"$\mathrm{TAPBPR}^{\mathrm{KO}}$", fontsize=8.5, fontweight="bold", color=NAVY, ha="center", va="center")
    ax_r.text(x_wt, 2.48, r"$\mathrm{TAPBPR}^{\mathrm{WT}}$", fontsize=8.5, fontweight="bold", color=NAVY, ha="center", va="center")
    ax_r.text(x_badge, 2.48, "TAPBPR Phenotype & Surface Assay", fontsize=8.5, fontweight="bold", color=NAVY, ha="left", va="center")

    for y, p in zip(y_coords, peptides):
        # KO dot (all three detected in KO)
        ax_r.scatter([x_ko], [y + 0.04], s=140, color=NAVY, edgecolor="white", linewidth=1.5, zorder=4)
        ax_r.text(x_ko, y - 0.23, "Detected", fontsize=7.5, color=SLATE, ha="center", va="center")

        # Connecting arrow KO -> WT
        ls = "--" if p["kind"] == "excluded" else "-"
        arr = FancyArrowPatch(
            (x_ko + 0.045, y + 0.04), (x_wt - 0.045, y + 0.04),
            arrowstyle="-|>,head_length=5.0,head_width=3.0",
            color=p["color"], linewidth=1.7, linestyle=ls, zorder=3,
        )
        ax_r.add_patch(arr)
        ax_r.text(
            (x_ko + x_wt) / 2, y + 0.20, p["arrow_lbl"],
            fontsize=7.3, fontweight="bold", color=p["color"], ha="center", va="center",
        )

        # WT marker encoding presentation status
        if p["kind"] == "excluded":
            ax_r.scatter([x_wt], [y + 0.04], s=145, facecolor="white", edgecolor=CRIMSON, linewidth=2.0, zorder=4)
            ax_r.text(x_wt, y + 0.04, "×", fontsize=11.0, fontweight="bold", color=CRIMSON, ha="center", va="center", zorder=5)
        elif p["kind"] == "independent":
            ax_r.scatter([x_wt], [y + 0.04], s=145, facecolor=TEAL, edgecolor="white", linewidth=1.5, zorder=4)
        else:
            # Restricted: dashed outer reference ring + smaller amber inner dot
            ax_r.scatter([x_wt], [y + 0.04], s=165, facecolor="none", edgecolor=AMBER, linewidth=1.3, linestyle="--", zorder=3)
            ax_r.scatter([x_wt], [y + 0.04], s=62, facecolor=AMBER, edgecolor="white", linewidth=1.0, zorder=4)

        ax_r.text(x_wt, y - 0.23, p["wt_status"], fontsize=7.5, fontweight="bold", color=p["color"], ha="center", va="center")

        # Phenotype badge + surface exchange assay summary
        ax_r.text(
            x_badge, y + 0.11, p["phenotype"],
            fontsize=8.3, fontweight="bold", color="white", ha="left", va="center",
            bbox=dict(boxstyle="round,pad=0.28", facecolor=p["color"], edgecolor="none"),
            zorder=4,
        )
        ax_r.text(
            x_badge, y - 0.19, p["assay"],
            fontsize=7.7, color=SLATE, ha="left", va="center", zorder=4,
        )

    # Main figure title and subtitle (well above Panel A & B titles)
    fig.suptitle(
        "Predicted HLA-A*68:02 Binding Affinity Does Not Predict TAPBPR Survival",
        fontsize=12.4, fontweight="bold", color=NAVY, x=0.52, y=0.965,
    )
    fig.text(
        0.52, 0.905,
        r"NetMHCpan $\mathrm{IC}_{50}$ predictions vs. LC-MS/MS presentation in $\mathrm{TAPBPR}^{\mathrm{KO}}$ and $\mathrm{TAPBPR}^{\mathrm{WT}}$ HeLa cells (Sinharay et al., 2026)",
        fontsize=8.7, color=SLATE, ha="center", va="top",
    )

    save_fig(fig, "fig3_affinity_vs_tapbpr")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    print(f"Generated figures in {OUT_DIR}")


if __name__ == "__main__":
    main()
