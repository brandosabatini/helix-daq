#!/usr/bin/env python3
"""Generate the 1200x800 HelixDAQ architecture illustration."""

from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as patches

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "docs" / "helixdaq_architecture.png"

fig, ax = plt.subplots(figsize=(12, 8), dpi=100)
fig.patch.set_facecolor("#0B132B")
ax.set_facecolor("#0B132B")
ax.set_xlim(0, 12)
ax.set_ylim(0, 8)
ax.axis("off")

ax.text(6, 7.42, "HelixDAQ: Genomic Data Acquisition & Epigenetic Engine",
        color="#5BC0BE", fontsize=18, fontweight="bold", ha="center")
ax.text(6, 7.02, "DAQ-inspired software pipeline  |  Information theory  |  DNA sequence integrity",
        color="#A9BCD0", fontsize=11, ha="center")

boxes = [
    (0.45, 3.75, 2.45, 2.1, "#1C2541", "#5BC0BE", "1. FASTA Input",
     "• DNA sequence records\n• A/C/G/T validation\n• Strand orientation"),
    (3.25, 3.75, 2.45, 2.1, "#1C2541", "#6FFFE9", "2. Level-1 Trigger",
     "• Length checks\n• Complement checks\n• Template repair demo"),
    (6.05, 3.75, 2.55, 2.1, "#1C2541", "#F4A261", "3. High-Level Trigger",
     "• Shannon entropy\n• ΔG stacking-term sum\n• CpG/methylation heuristic"),
    (8.95, 3.75, 2.6, 2.1, "#1C2541", "#E76F51", "4. Parity Archive",
     "• 2-bit base encoding\n• XOR parity checks\n• JSON report output"),
]

for x, y, width, height, face, edge, title, body in boxes:
    patch = patches.FancyBboxPatch(
        (x, y), width, height, boxstyle="round,pad=0.12",
        facecolor=face, edgecolor=edge, linewidth=2,
    )
    ax.add_patch(patch)
    ax.text(x + width / 2, y + height - 0.42, title, color=edge,
            fontsize=11, fontweight="bold", ha="center", va="center")
    ax.text(x + 0.16, y + height - 0.86, body, color="#FFFFFF",
            fontsize=9.5, ha="left", va="top", linespacing=1.5)

arrow = dict(arrowstyle="->,head_width=0.30,head_length=0.30", color="#5BC0BE", lw=2.2)
for left, right in [(2.95, 3.20), (5.75, 6.00), (8.65, 8.90)]:
    ax.annotate("", xy=(right, 4.80), xytext=(left, 4.80), arrowprops=arrow)

footer = patches.FancyBboxPatch(
    (0.65, 1.0), 10.7, 1.85, boxstyle="round,pad=0.12",
    facecolor="#141E36", edgecolor="#3A506B", linewidth=1.5,
)
ax.add_patch(footer)
ax.text(6, 2.42, "Interpretation and scope",
        color="#6FFFE9", fontsize=12, fontweight="bold", ha="center")
ax.text(6, 1.78,
        "Metrics are educational approximations, not clinical or validated biological predictions.\n"
        "Parity can detect some bit errors; it does not provide general error correction.",
        color="#E0E1DD", fontsize=10.5, ha="center", va="center", linespacing=1.6)

fig.tight_layout()
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUTPUT, dpi=100, facecolor=fig.get_facecolor())
plt.close(fig)
print(f"Saved 1200x800 architecture image to {OUTPUT}")
