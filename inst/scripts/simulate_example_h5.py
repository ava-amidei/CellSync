#!/usr/bin/env python3
"""Build the simulated Mission Bio H5 shipped as inst/extdata/TAP-0000.h5.

Every value in the output is simulated. The only fixed input is the assay
design in simulated_example_panel.json (amplicon and antibody panels, VDJ
features, and variant sites placed at random positions inside the amplicons).
No patient or sample data is read.

The simulated sample has 200 cells:
  * 130 myeloma (tumor) cells: CD138+/CD38+/BCMA+/GPRC5D+, CD45-low,
    clonal kappa light chain, gain of 1q, loss of chromosome 13 (so germline
    heterozygous SNPs on chr13 show LOH), a clonal KRAS G12D and a TP53
    R273H subclone in 60 of the 130 tumor cells.
  * 70 normal cells: T cells, B cells and myeloid cells, diploid.
Allelic dropout (~8%), missing calls, and NB-distributed read depth are added.

Usage:
  python3 inst/scripts/simulate_example_h5.py [output.h5]
Requires numpy and h5py.
"""
import json
import os
import sys

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = json.load(open(os.path.join(HERE, "simulated_example_panel.json")))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    HERE, "..", "extdata", "TAP-0000.h5")

SAMPLE = "TAP-0000"
N_TUMOR, N_NORMAL = 130, 70
N_CELLS = N_TUMOR + N_NORMAL
N_EMPTY_DNA, N_EMPTY_PROT = 1800, 1800
rng = np.random.default_rng(20261202)

amp = SPEC["panel"]["amplicons"]
ab = SPEC["panel"]["antibodies"]
vdj = SPEC["panel"]["vdj"]
sites = SPEC["sites"]
n_amp, n_ab, n_vdj, n_var = len(amp["id"]), len(ab["id"]), len(vdj["id"]), len(sites)


def barcodes(n, exclude=()):
    out, seen = [], set(exclude)
    while len(out) < n:
        b = "".join(rng.choice(list("ACGT"), 18))
        if b not in seen:
            seen.add(b)
            out.append(b)
    return out


# ---- cells -----------------------------------------------------------------
cell_bc = sorted(barcodes(N_CELLS))
is_tumor = np.zeros(N_CELLS, bool)
is_tumor[rng.choice(N_CELLS, N_TUMOR, replace=False)] = True
tumor_idx = np.where(is_tumor)[0]
tp53_sub = np.zeros(N_CELLS, bool)
tp53_sub[rng.choice(tumor_idx, 60, replace=False)] = True
normal_type = np.array([""] * N_CELLS, dtype=object)
normal_idx = np.where(~is_tumor)[0]
normal_type[normal_idx] = rng.choice(["T", "B", "myeloid"], len(normal_idx), p=[0.5, 0.2, 0.3])

# ---- copy number -------------------------------------------------------------
chrom = np.array(amp["CHROM"])
start = np.array(amp["start_pos"])
cn = np.full((N_CELLS, n_amp), 2.0)
gain_1q = (chrom == "1") & (start > 125_000_000)  # hg19 chr1 centromere ~125 Mb
loss_13 = chrom == "13"
cn[np.ix_(is_tumor, gain_1q)] = 3
cn[np.ix_(is_tumor, loss_13)] = 1

amp_eff = rng.lognormal(0, 0.6, n_amp)
amp_eff /= amp_eff.mean()
cell_depth = rng.lognormal(np.log(60_000), 0.7, N_CELLS)
mu = cell_depth[:, None] * amp_eff[None, :] / n_amp * cn / 2
size = 15.0
read_counts = rng.negative_binomial(size, size / (size + mu)).astype(np.int32)
r2_read_counts = np.round(read_counts * rng.uniform(0.95, 1.0, read_counts.shape)).astype(np.int32)

norm = read_counts / read_counts.sum(1, keepdims=True)
ref_profile = np.median(norm[~is_tumor], 0)
ploidy = 2 * norm / np.where(ref_profile > 0, ref_profile, np.nan)
ploidy = np.nan_to_num(ploidy, nan=-1.0)
flat = np.clip(np.round(ploidy), -1, 8)
smooth = flat.copy()
cnv_label = np.where(is_tumor, "1:2:1", "1:1:1").astype(object)
cnv_label[rng.choice(N_CELLS, 10, replace=False)] = "Ambiguous"

# ---- variants -----------------------------------------------------------------
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
ref = np.array([s["REF"] for s in sites])
alt = np.array([TRANSITION[r] for r in ref])
role = np.array([s["role"] for s in sites], dtype=object)
var_chrom = np.array([s["CHROM"] for s in sites])
var_pos = np.array([s["POS"] for s in sites])
var_amp = np.array([s["amplicon"] for s in sites])

bg = np.where(role == "bg")[0]
germ_het = rng.choice(bg, 70, replace=False)
germ_hom = rng.choice(np.setdiff1d(bg, germ_het), 15, replace=False)
role[germ_het] = "germline_het"
role[germ_hom] = "germline_hom"
# make sure several heterozygous SNPs sit on chr13 so the LOH is visible
chr13_bg = np.setdiff1d(np.where((var_chrom == "13") & (role == "bg"))[0], germ_hom)
role[rng.choice(chr13_bg, min(6, len(chr13_bg)), replace=False)] = "germline_het"

# true alt-allele fraction per cell x variant
true_af = np.zeros((N_CELLS, n_var))
true_af[:, role == "germline_het"] = 0.5
true_af[:, role == "germline_hom"] = 1.0
loh_sites = (role == "germline_het") & (var_chrom == "13")
loh_keep_alt = rng.random(n_var) < 0.5
for j in np.where(loh_sites)[0]:
    true_af[is_tumor, j] = 1.0 if loh_keep_alt[j] else 0.0
true_af[is_tumor, role == "KRAS_G12D"] = 0.5
true_af[tp53_sub, role == "TP53_R273H"] = 0.5

# allelic dropout on heterozygous calls
het = true_af == 0.5
ado = het & (rng.random(het.shape) < 0.08)
true_af[ado] = rng.choice([0.0, 1.0], ado.sum())

amp_index = {a: i for i, a in enumerate(amp["id"])}
dp_mu = cell_depth[:, None] * amp_eff[[amp_index[a] for a in var_amp]][None, :] / n_amp * 0.6
DP = rng.negative_binomial(5, 5 / (5 + dp_mu))
DP[rng.random(DP.shape) < 0.03] = 0
DP = np.clip(DP, 0, 65535).astype(np.uint16)
alt_reads = rng.binomial(DP, np.clip(true_af * 0.99 + 0.002, 0, 1))
with np.errstate(invalid="ignore", divide="ignore"):
    AF = np.where(DP > 0, 100.0 * alt_reads / DP, 0.0)
NGT = np.where(AF >= 95, 2, np.where(AF >= 30, 1, 0)).astype(np.int8)
NGT[DP < 3] = 3
GQ = np.clip(np.round(10 * np.log1p(DP.astype(float)) + rng.normal(0, 3, DP.shape)), 0, 99).astype(np.int8)
GQ[DP == 0] = 0
FILTER_MASK = (DP < 10) | (GQ < 30) | (NGT == 3)

var_id = np.array([f"chr{c}:{p}:{r}/{a}" for c, p, r, a in zip(var_chrom, var_pos, ref, alt)])
bulk_af = np.round(true_af.mean(0) * 100 / 100 + rng.normal(0, 0.003, n_var), 5).clip(0, 1).astype(np.float32)
qual = (rng.lognormal(np.log(9000), 1.2, n_var)).astype(np.float32)
var_ca_filtered = np.ones(n_var, np.uint8)
var_ca_filtered[rng.choice(n_var, 4, replace=False)] = 0
cell_filtered = np.zeros(N_CELLS, np.uint8)
cell_filtered[rng.choice(N_CELLS, 10, replace=False)] = 1

# ---- protein ------------------------------------------------------------------
ab_ids = ab["id"]
base = {k: 1.0 for k in ab_ids}
profiles = {
    "tumor": {"CD138(Syndecan-1)": 40, "CD38": 30, "CD269(BCMA)": 20, "GPRC5D": 15,
              "CD307e(FcRL5)": 8, "CD200(OX2)": 6, "CD56(NCAM)": 8, "CD81(TAPA-1)": 3,
              "CD47": 6, "CD45": 0.3},
    "T": {"CD3": 30, "CD7": 15, "CD28": 10, "CD45": 25, "CD47": 6, "CD81(TAPA-1)": 4},
    "B": {"CD19": 25, "CD22": 15, "HLA-DR": 20, "CD45": 25, "CD81(TAPA-1)": 8, "CD47": 6},
    "myeloid": {"CD33": 25, "CD117(c-kit)": 6, "HLA-DR": 15, "CD45": 20, "CD83": 4, "CD47": 6},
}
prot_lib = rng.lognormal(np.log(1500), 0.8, N_CELLS)
prot = np.zeros((N_CELLS, n_ab), np.int64)
for i in range(N_CELLS):
    prof = profiles["tumor" if is_tumor[i] else normal_type[i]]
    w = np.array([prof.get(k, base[k]) for k in ab_ids]) * rng.lognormal(0, 0.3, n_ab)
    prot[i] = rng.multinomial(int(prot_lib[i]), w / w.sum())

# Empty droplets carry tens of ambient antibody reads, as in real Tapestri runs.
ambient = np.array([2.0 if k in ("CD45", "CD38", "CD138(Syndecan-1)") else 1.0 for k in ab_ids])
empty_prot_bc = barcodes(N_EMPTY_PROT, exclude=cell_bc)
empty_prot = np.stack([rng.multinomial(int(n), ambient / ambient.sum())
                       for n in np.ceil(rng.lognormal(np.log(150), 0.4, N_EMPTY_PROT))]).astype(np.int64)

# ---- VDJ ------------------------------------------------------------------------
vdj_ids, vdj_chain, vdj_gene = vdj["id"], vdj["chain"], vdj["gene"]
def pick(chain, gene):
    return [i for i in range(n_vdj) if vdj_chain[i] == chain and vdj_gene[i] == gene]
# one clonal heavy (V-D-J) + kappa light (V-J) rearrangement for the tumor
tumor_clone = [pick("IGH", "V")[3], pick("IGH", "D")[7], pick("IGH", "J")[1],
               pick("IGK", "V")[2], pick("IGK", "J")[0]]
vdj_counts = np.zeros((N_CELLS, n_vdj), np.int64)
for i in range(N_CELLS):
    if is_tumor[i]:
        for j in tumor_clone:
            vdj_counts[i, j] = 1 + rng.poisson(rng.lognormal(np.log(150), 0.8))
    elif normal_type[i] == "B":
        light = "IGK" if rng.random() < 0.6 else "IGL"
        for opts in (pick("IGH", "V"), pick("IGH", "D"), pick("IGH", "J"),
                     pick(light, "V"), pick(light, "J")):
            vdj_counts[i, rng.choice(opts)] = 1 + rng.poisson(20)

# ---- all_barcodes (cells + empty droplets) --------------------------------------
empty_dna_bc = barcodes(N_EMPTY_DNA, exclude=cell_bc + empty_prot_bc)
all_dna_bc = cell_bc + empty_dna_bc
order = np.argsort(all_dna_bc)
all_dna_bc = [all_dna_bc[k] for k in order]
empty_rc = rng.poisson(rng.lognormal(-3, 2, (N_EMPTY_DNA, 1)) * amp_eff[None, :]).astype(np.int32)
all_rc = np.concatenate([read_counts, empty_rc])[order]
all_r2 = np.concatenate([r2_read_counts, empty_rc])[order]
is_cell_all = np.array([k < N_CELLS for k in order])
assign = np.where(is_cell_all, "valid-cell", "invalid-incomplete").astype(object)
cluster = np.where(is_cell_all, "0", "nan").astype(object)
r2 = np.where(is_cell_all, rng.uniform(0.8, 1.0, len(order)), np.nan)
scaled = np.where(is_cell_all, rng.uniform(0.5, 1.5, len(order)), np.nan)
ux = np.where(is_cell_all, rng.normal(5, 1, len(order)), np.nan).astype(np.float32)
uy = np.where(is_cell_all, rng.normal(5, 1, len(order)), np.nan).astype(np.float32)

all_prot_bc = cell_bc + empty_prot_bc
porder = np.argsort(all_prot_bc)
all_prot_bc = [all_prot_bc[k] for k in porder]
all_prot = np.concatenate([prot, empty_prot])[porder]

# ---- metadata -------------------------------------------------------------------
n_rp = int(read_counts.sum() * 1.2)
dna_meta = {
    "avg_mapping_error_rate": 0.007, "avg_panel_uniformity": 0.9,
    "avg_r1_length": "98", "avg_r2_length": "151", "avg_read_length": "125",
    "barcode_version": "V2", "genome_filename": "ucsc_hg19.fa", "genome_version": "hg19",
    "n_R1_reads": str(n_rp), "n_R2_reads": str(n_rp), "n_amplicons": n_amp,
    "n_bases_r1": n_rp * 98, "n_bases_r1_q30": int(n_rp * 98 * 0.96),
    "n_bases_r2": n_rp * 98, "n_bases_r2_q30": int(n_rp * 98 * 0.95),
    "n_cell_barcode_bases": n_rp * 36, "n_cell_barcode_bases_q30": int(n_rp * 36 * 0.97),
    "n_cells": N_CELLS, "n_read_pairs": n_rp, "n_read_pairs_discarded": int(n_rp * 0.015),
    "n_read_pairs_mapped_to_cells": int(read_counts.sum()), "n_read_pairs_trimmed": int(n_rp * 0.99),
    "n_read_pairs_valid_cell_barcodes": int(n_rp * 0.98), "n_reads_mapped": 2 * n_rp,
    "n_reads_mapped_and_paired": str(2 * n_rp), "n_reads_mapped_insert": int(1.8 * n_rp),
    "n_reads_properly_paired": str(int(1.85 * n_rp)), "panel_name": SPEC["panel"]["dna_panel_name"],
    "pipeline_version": "3.6", "qc_bc_constant1_read_rate": 0.98, "qc_bc_constant2_read_rate": 0.97,
    "qc_gc_content": 0.46, "qc_max_n": 0.0025, "qc_q30_rate": 0.96,
    "sample_name": np.array([[SAMPLE]]), "selected_method": "corr_umap",
}
n_prp = int(all_prot.sum() * 1.1)
prot_meta = {
    "n_antibodies": n_ab, "n_bases_r1": n_prp * 150, "n_bases_r1_q30": int(n_prp * 150 * 0.97),
    "n_bases_r2": n_prp * 150, "n_bases_r2_q30": int(n_prp * 150 * 0.98),
    "n_candidate_barcodes": len(all_prot_bc), "n_cell_barcode_bases": n_prp * 50,
    "n_cell_barcode_bases_q30": int(n_prp * 50 * 0.98), "n_read_pairs": n_prp,
    "n_read_pairs_after_candidate_barcode_filtering": int(n_prp * 0.93),
    "n_read_pairs_discarded": int(n_prp * 0.05), "n_read_pairs_invalid_ab_barcodes": int(n_prp * 0.04),
    "n_read_pairs_trimmed": int(n_prp * 0.99), "n_read_pairs_valid_ab_barcodes": int(n_prp * 0.94),
    "n_read_pairs_valid_cell_barcodes": int(n_prp * 0.99), "panel_name": SPEC["panel"]["protein_panel_name"],
    "pipeline_version": "4.2.0", "qc_bc_constant1_read_rate": 0.99, "qc_bc_constant2_read_rate": 0.98,
    "qc_gc_content": 0.52, "qc_max_n": 0.0025, "qc_q30_rate": 0.97,
    "sample_name": np.array([[SAMPLE]]),
}
dmx_used = {vid: "Used" for vid in var_id[role == "germline_het"][:40]}
var_meta = dict(dna_meta)
var_meta.update({
    "ado_rate": "NA", "dmx_assigned_ambiguous": 0.0, "dmx_assigned_cell": 1.0,
    "dmx_assigned_doublet": 0.0, "dmx_method": "genotype", "dmx_samples_found": 1,
    "dmx_variants": json.dumps(dmx_used), "dmx_variants_discarded": 0,
    "dmx_variants_used": len(dmx_used), "high_quality_variants": 0, "iterations": 10,
    "min_cell_completeness": 50, "min_dp": 10, "min_gq": 30, "min_mut_prct_cells": 1,
    "min_prct_cells": 50, "n_cores": 4, "n_passing_cells": float(N_CELLS - cell_filtered.sum()),
    "n_passing_variants": float(n_var), "vaf_het": 30, "vaf_hom": 95, "vaf_ref": 5,
    "variant_caller": "sentieon",
})
dna_assay_meta = dict(dna_meta)
dna_assay_meta["spikein.hash"] = "".join(rng.choice(list("0123456789abcdef"), 64))

# ---- write ----------------------------------------------------------------------
INT = {"start_pos": np.int64, "end_pos": np.int64}
S = lambda x: np.array([str(v).encode() for v in x])


def layer(g, name, data):
    # Gzip the cell x feature matrices, as Tapestri does, so the file stays
    # under Bioconductor's 5 MB limit. Compression does not change the values.
    return g.create_dataset(name, data=data, compression="gzip",
                            compression_opts=9, shuffle=True)


def write_meta(g, meta):
    for k, v in meta.items():
        if isinstance(v, np.ndarray):
            g.create_dataset(k, data=np.char.encode(v.astype(str)))
        elif isinstance(v, str):
            g.create_dataset(k, data=np.bytes_(v))
        elif isinstance(v, float):
            g.create_dataset(k, data=np.float64(v))
        else:
            g.create_dataset(k, data=np.int64(v))


os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
with h5py.File(OUT, "w") as f:
    ca_amp = lambda g: [g.create_dataset("ca/CHROM", data=S(amp["CHROM"])),
                        g.create_dataset("ca/end_pos", data=np.array(amp["end_pos"], np.int64)),
                        g.create_dataset("ca/id", data=S(amp["id"])),
                        g.create_dataset("ca/start_pos", data=np.array(amp["start_pos"], np.int64))]

    # all_barcodes/dna_read_counts
    g = f.create_group("all_barcodes/dna_read_counts")
    ca_amp(g)
    layer(g, "layers/r2_read_counts", data=all_r2)
    layer(g, "layers/read_counts", data=all_rc)
    write_meta(g.create_group("metadata"), dna_meta)
    for k, v in {"assignment": assign, "assignment-completeness": assign,
                 "assignment-corr_umap": assign}.items():
        g.create_dataset("ra/" + k, data=S(v))
    g.create_dataset("ra/barcode", data=S(all_dna_bc))
    g.create_dataset("ra/cluster", data=S(cluster))
    g.create_dataset("ra/r2", data=r2)
    g.create_dataset("ra/sample_name", data=S([SAMPLE] * len(all_dna_bc)))
    g.create_dataset("ra/scaled-cov", data=scaled)
    g.create_dataset("ra/umap_x", data=ux)
    g.create_dataset("ra/umap_y", data=uy)

    # all_barcodes/protein_read_counts
    g = f.create_group("all_barcodes/protein_read_counts")
    for k in ("antibody_id", "antibody_sequence", "id"):
        g.create_dataset("ca/" + k, data=S(ab[k]))
    layer(g, "layers/read_counts", data=all_prot)
    write_meta(g.create_group("metadata"), prot_meta)
    g.create_dataset("ra/barcode", data=S(all_prot_bc))
    g.create_dataset("ra/sample_name", data=S([SAMPLE] * len(all_prot_bc)))

    # assays/dna_read_counts
    g = f.create_group("assays/dna_read_counts")
    ca_amp(g)
    g.create_dataset("ca/gene_name", data=S(amp["gene_name"]))
    g.create_dataset("ca/purpose", data=S(amp["purpose"]))
    g.create_dataset("ca/r1_counts", data=(read_counts.sum(0) * 15).astype(np.int64))
    g.create_dataset("ca/r2_counts", data=(r2_read_counts.sum(0) * 15).astype(np.int64))
    layer(g, "layers/flat-ploidy", data=flat)
    layer(g, "layers/ploidy", data=ploidy)
    layer(g, "layers/read_counts", data=read_counts)
    layer(g, "layers/smooth-flat-ploidy", data=smooth)
    write_meta(g.create_group("metadata"), dna_assay_meta)
    g.create_dataset("ra/barcode", data=S(cell_bc))
    g.create_dataset("ra/cnv-label", data=S(cnv_label))
    g.create_dataset("ra/sample_name", data=S([SAMPLE] * N_CELLS))

    # assays/dna_variants
    g = f.create_group("assays/dna_variants")
    g.create_dataset("ca/ALT", data=S(alt))
    g.create_dataset("ca/Bulk_AF", data=bulk_af)
    g.create_dataset("ca/CHROM", data=S(var_chrom))
    g.create_dataset("ca/POS", data=var_pos.astype(np.int32))
    g.create_dataset("ca/QUAL", data=qual)
    g.create_dataset("ca/REF", data=S(ref))
    g.create_dataset("ca/amplicon", data=S(var_amp))
    g.create_dataset("ca/filtered", data=var_ca_filtered)
    g.create_dataset("ca/id", data=S(var_id))
    layer(g, "layers/AF", data=AF.astype(np.float64))
    layer(g, "layers/DP", data=DP)
    layer(g, "layers/FILTER_MASK", data=FILTER_MASK)
    layer(g, "layers/GQ", data=GQ)
    layer(g, "layers/NGT", data=NGT)
    write_meta(g.create_group("metadata"), var_meta)
    g.create_dataset("ra/barcode", data=S(cell_bc))
    g.create_dataset("ra/dmx_sample_name", data=S([SAMPLE] * N_CELLS))
    g.create_dataset("ra/filtered", data=cell_filtered)
    g.create_dataset("ra/label", data=S([SAMPLE] * N_CELLS))
    g.create_dataset("ra/sample_name", data=S([SAMPLE] * N_CELLS))

    # assays/protein_read_counts
    g = f.create_group("assays/protein_read_counts")
    for k in ("antibody_id", "antibody_sequence", "id"):
        g.create_dataset("ca/" + k, data=S(ab[k]))
    layer(g, "layers/read_counts", data=prot)
    write_meta(g.create_group("metadata"), prot_meta)
    g.create_dataset("ra/barcode", data=S(cell_bc))
    g.create_dataset("ra/sample_name", data=S([SAMPLE] * N_CELLS))

    # assays/vdj_read_counts
    g = f.create_group("assays/vdj_read_counts")
    g.create_dataset("ca/chain", data=S(vdj_chain))
    g.create_dataset("ca/gene", data=S(vdj_gene))
    g.create_dataset("ca/id", data=S(vdj_ids))
    layer(g, "layers/read_counts", data=vdj_counts)
    write_meta(g.create_group("metadata"), {
        "n_cells": N_CELLS, "reads_per_cell": float(vdj_counts.sum() / N_CELLS),
        "sample_name": np.array([[SAMPLE]]), "total_reads": int(vdj_counts.sum())})
    g.create_dataset("ra/barcode", data=S(cell_bc))
    g.create_dataset("ra/sample_name", data=S([SAMPLE] * N_CELLS))

    m = f.create_group("metadata")
    m.create_dataset("date_created", data=np.bytes_("2026-12-02"))
    m.create_dataset("sdk_version", data=np.bytes_("5.6.2"))
    m.create_dataset("simulated", data=np.bytes_(
        "All values simulated by inst/scripts/simulate_example_h5.py; no patient data."))

print(f"wrote {OUT}: {N_CELLS} cells ({N_TUMOR} tumor), {n_amp} amplicons, {n_var} variants")
