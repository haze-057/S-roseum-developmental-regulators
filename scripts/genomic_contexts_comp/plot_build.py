import argparse
import json
from pathlib import Path

import pandas as pd
from matplotlib.patches import Patch
from pygenomeviz import GenomeViz

BASE_DIR = Path(__file__).resolve().parents[2]

# Regions for chromosome synteny comparison
chromosome_regions = [
    "S. roseum chromosome",
    "S. vulgare",
    "S. fragile",
    "Sphaerisporangium aureirubrum",
    "S. coelicolor",
    "F. alni",
    "A. missouriensis",
]

plasmid_regions = [
    "S. roseum chromosome",
    "S. roseum plasmid",
]

bldc_seven_regions = [
    "Sro_pl",
    "Sco_chr",
    "Sau_chr",
    "Sfr_chr",
    "Sro_chr1",
    "Svu_chr",
    "Ami_chr",
    "Fal_chr",
]


def draw_synteny(regions, filename, *, bldc=False, bldc_seven=False, roseum_subroseum=False):
    output = BASE_DIR / "results"
    if roseum_subroseum:
        output /= "roseum_subroseum"
    elif bldc_seven:
        output /= "bldc_seven"
        bldc = True
    elif bldc:
        output /= "bldc"

    with open(output / "neighborhoods.json", "r", encoding="utf-8") as f:
        result = json.load(f)

    result = pd.DataFrame(result)

    # All-vs-all neighborhood BLASTP results
    hits = pd.read_csv(
        output / "neighborhood_hits.csv",
        header=0,
        names=[
            "qseqid", "sseqid", "pident", "length",
            "qlen", "slen", "evalue", "bitscore",
            "qstart", "qend", "sstart", "send"
        ],
    )

    # Keep alignments covering at least 70% of both proteins
    hits = hits[
        ((hits["qend"] - hits["qstart"] + 1) / hits["qlen"] >= 0.7)
        & ((hits["send"] - hits["sstart"] + 1) / hits["slen"] >= 0.7)
        & (hits["evalue"] <= 1e-5)
    ].copy()

    # FASTA IDs end with the locus tag
    hits["qgene"] = hits["qseqid"].str.split("__").str[-1]
    hits["sgene"] = hits["sseqid"].str.split("__").str[-1]

    # Remove reverse duplicates and repeated HSPs
    hits["pair"] = [
        tuple(sorted((q, s)))
        for q, s in zip(hits["qgene"], hits["sgene"])
    ]
    hits = (
        hits.sort_values("bitscore", ascending=False)
        .drop_duplicates("pair")
    )

    if regions is None:
        # Use the extraction order for panels without an explicit region list.
        regions = result["Region"].drop_duplicates().tolist()
    reference_region = regions[0] if bldc or roseum_subroseum else "S. roseum chromosome"
    if bldc_seven:
        reference_region = "Sro_chr1"

    # Normalize coordinates around each target gene
    coordinates = {}
    for region, group in result.groupby("Region"):
        target = group.loc[
            group["position count from target cds"] == 0
        ].iloc[0]

        target_center = (target["start"] + target["end"]) / 2
        reverse = target["strand"] == "-"

        for _, gene in group.iterrows():
            start, end = int(gene["start"]), int(gene["end"])
            pos = int(gene["position count from target cds"])

            # Unwrap the circular S. roseum plasmid
            if region in ("S. roseum plasmid", "Sro_pl"):
                if pos < 0 and start > target["start"]:
                    start -= 28204
                    end -= 28204
                elif pos > 0 and start < target["start"]:
                    start += 28204
                    end += 28204

            start -= target_center
            end -= target_center
            strand = 1 if gene["strand"] == "+" else -1

            # Orient the target gene to the right
            if reverse:
                start, end = -end, -start
                strand = -strand

            coordinates[gene["locus_tag"]] = {
                "region": region,
                "start": start,
                "end": end,
                "strand": strand,
                "position": pos,
                "annotation": str(gene["Gene(annotation)"]),
                "comparison_target": gene.get("comparison_target", ""),
            }

    # Color groups based on the reference neighborhood
    reference = result[
        (result["Region"] == reference_region)
        & result["position count from target cds"].between(0, 7)
    ].sort_values("position count from target cds")

    palette = [
        "#3274B8", "#39A48B", "#A17AC4", "#D99A35",
        "#CB6481", "#799F48", "#4FA4B8", "#967B65"
    ]

    colors = {
        row["locus_tag"]: palette[i]
        for i, (_, row) in enumerate(reference.iterrows())
    }

    # Transfer the color to homologous genes
    best_matches = {}

    for _, hit in hits.iterrows():
        q, s = hit["qgene"], hit["sgene"]

        if q in colors and s in coordinates and s not in colors:
            best_matches.setdefault(s, []).append(
                (hit["bitscore"], colors[q])
            )
        if s in colors and q in coordinates and q not in colors:
            best_matches.setdefault(q, []).append(
                (hit["bitscore"], colors[s])
            )

    for gene, candidates in best_matches.items():
        colors[gene] = max(candidates)[1]

    selected = {
        gene: info
        for gene, info in coordinates.items()
        if info["region"] in regions
    }

    left = min(g["start"] for g in selected.values())
    right = max(g["end"] for g in selected.values())
    shift = int(-left + 200)
    width = int(right - left + 400)

    gv = GenomeViz(
        fig_width=17,
        fig_track_height=0.85,
        feature_track_ratio=0.4,
    )
    gv.set_scale_bar()

    show_operon = not bldc and "S. roseum plasmid" in regions

    for region in regions:
        track = gv.add_feature_track(region, width, labelsize=13)
        if roseum_subroseum:
            track.set_label({
                "Sro_pl": "S. roseum plasmid",
                "Ssu_chr": "S. subroseum CGMCC 4.2132",
            }[region])

        if show_operon and region == "S. roseum plasmid":
            track.add_subtrack(
                name="operon",
                ratio=0.35,
                ylim=(0, 1)
            )

        for locus, gene in selected.items():
            if gene["region"] != region:
                continue

            start = int(gene["start"] + shift)
            end = int(gene["end"] + shift)

            is_target = gene["position"] == 0
            is_neighbor_bldc = not (bldc or roseum_subroseum) and "bldc" in gene["annotation"].lower()

            color = colors.get(locus, "#C5C5C5")
            if is_target:
                color = "#3274B8"
            if is_neighbor_bldc:
                color = "#E69F00"

            label = (
                "BldC" if is_neighbor_bldc or (bldc and is_target)
                else "SALP" if is_target and "plasmid" in region
                else "SsgB-like" if is_target
                else ""
            )

            if roseum_subroseum:
                label = gene["comparison_target"]
                if label == "SALP":
                    color = "#E69F00"

            track.add_feature(
                start, end, gene["strand"],
                plotstyle="bigarrow",
                fc=color,
                lw=0.5,
                label=label,
                text_kws=dict(rotation=0, size=8, vpos="top"),
            )

    # Connect homologous genes in adjacent tracks
    for _, hit in hits.iterrows():
        q, s = hit["qgene"], hit["sgene"]

        if q not in selected or s not in selected:
            continue

        g1, g2 = selected[q], selected[s]
        if g1["region"] == g2["region"]:
            continue

        i = regions.index(g1["region"])
        j = regions.index(g2["region"])

        if abs(i - j) != 1:
            continue

        def link_coords(gene):
            a = int(gene["start"] + shift)
            b = int(gene["end"] + shift)
            return (a, b) if gene["strand"] == 1 else (b, a)

        gv.add_link(
            (g1["region"], *link_coords(g1)),
            (g2["region"], *link_coords(g2)),
            alpha=0.45,
            color="#AAAAAA",
            inverted_color="#D97979",
            v=float(hit["pident"]),
            vmin=25,
            vmax=100,
            curve=True,
        )

    fig = gv.plotfig(fast_render=False)

    legend_handles = [
        Patch(color="#3274B8", label="BldC" if bldc else "SsgB-like / SALP")
    ]

    if roseum_subroseum:
        legend_handles = [
            Patch(color="#3274B8", label="BldC-like"),
            Patch(color="#E69F00", label="SALP"),
        ]

    if show_operon:
        legend_handles.append(
            Patch(color="#E69F00", label="BldC-family regulator")
        )

    if reference_region in regions:
        for _, gene in reference.iterrows():
            if gene["position count from target cds"] == 0:
                continue

            locus = gene["locus_tag"]
            annotation = gene["Gene(annotation)"]

            legend_handles.append(
                Patch(
                    color=colors[locus],
                    label=f"{locus} — {annotation}"
                )
            )

    legend_handles.append(
        Patch(color="#C5C5C5", label="Other CDS")
    )

    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.04),
        ncol=2,
        frameon=False,
        fontsize=9
    )


    if show_operon:
        operon_genes = [
            "SROS_RS45360",
            "SROS_RS53650",
            "SROS_RS45370",
            "SROS_RS45375",
            "SROS_RS45380",
            "SROS_RS46820",
            "SROS_RS45390",
            "SROS_RS45395",
            "SROS_RS45400",
            "SROS_RS45405",
            "SROS_RS45410",
        ]

        left = min(
            coordinates[g]["start"] for g in operon_genes
        ) + shift

        right = max(
            coordinates[g]["end"] for g in operon_genes
        ) + shift

        plasmid_track = next(
            t for t in gv.feature_tracks
            if t.name == "S. roseum plasmid"
        )

        ax = plasmid_track.get_subtrack("operon").ax

        ax.plot(
            [left, left, right, right],
            [0.2, 0.5, 0.5, 0.2],
            color="black",
            lw=1.2
        )

        ax.text(
            (left + right) / 2,
            0.65,
            "Predicted operon",
            ha="center",
            fontsize=10
        )

    fig.savefig(output / f"{filename}.svg", bbox_inches="tight")
    gv.savefig_html(
        output / f"{filename}.html",
        figure=fig
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot genomic neighborhood synteny.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--bldc", action="store_true", help="Plot the BldC panel.")
    group.add_argument("--bldc-seven", action="store_true", help="Plot the seven-organism BldC panel.")
    group.add_argument("--roseum-subroseum", action="store_true", help="Plot the roseum and subroseum comparison.")
    args = parser.parse_args()
    if args.roseum_subroseum:
        draw_synteny(None, "roseum_subroseum_synteny", roseum_subroseum=True)
    elif args.bldc:
        draw_synteny(None, "bldc_synteny", bldc=True)
    elif args.bldc_seven:
        draw_synteny(bldc_seven_regions, "bldc_seven_synteny", bldc_seven=True)
    else:
        draw_synteny(chromosome_regions, "chromosome_synteny")
        draw_synteny(plasmid_regions, "plasmid_comparison")
