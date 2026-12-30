# OpenScanBenchy — 3D scanner benchmark results

Volumetric-IoU and surface-accuracy rankings of **42 community scans** of the
[OpenScan Benchy](https://github.com/OpenScanEu/OpenScanBenchy) against the CAD reference,
measured on two regions that every scanner must get right: the **front of the head**
(face, horns, helmet front, raised fist) and the **sword** (axe blade and grip).

> Built with **Lumo 2.0 Max** — registration, scoring, ranking images and this report were produced by Lumo.

![Front of head — IoU ranking, top rows](figures/previews/ranking_head_front_iou_all_s1.jpg)

## Headline results

**Front of head, sorted by volumetric IoU**

| # | Scanner | IoU | F@0.1 mm | Chamfer | scale |
|---|---|---|---|---|---|
| 1 | CT Scanner — Anon | 0.9685 | 0.930 | 0.046 mm | 0.9971 |
| 2 | Zeiss ATOS-Q (MV100) — Anon | 0.9564 | 0.905 | 0.066 mm | 0.9969 |
| 3 | OpenScan Classic + Daheng 21mpx — OpenScan_Thomas | 0.9526 | 0.856 | 0.077 mm | 0.9997 |
| 4 | iTero Lumina intraoral — Dr. Spencer Smith | 0.9504 | 0.849 | 0.079 mm | 1.0012 |
| 5 | Zeiss ATOS-Q (MV170) — Anon | 0.9501 | 0.864 | 0.079 mm | 0.9968 |
| 6 | OpenScan Classic with Daheng 6mpx — OpenScan_Thomas | 0.9479 | 0.827 | 0.085 mm | 0.9972 |
| 7 | OpenScan Mini (imx519) — OpenScan_Thomas | 0.9476 | 0.838 | 0.084 mm | 0.9986 |
| 8 | OpenScan Mini (hawkeye) — OpenScan_Thomas | 0.9473 | 0.836 | 0.085 mm | 0.9974 |
| 9 | Artec Space Spider — Caleb | 0.9467 | 0.856 | 0.086 mm | 0.9966 |
| 10 | Creality Raptor — RhiffSta | 0.9413 | 0.837 | 0.090 mm | 1.0003 |

**Sword, sorted by volumetric IoU**

| # | Scanner | IoU | F@0.1 mm | Chamfer | scale |
|---|---|---|---|---|---|
| 1 | Zeiss ATOS-Q (MV100) — Anon | 0.9592 | 0.965 | 0.036 mm | 0.9969 |
| 2 | Zeiss ATOS-Q (MV170) — Anon | 0.9537 | 0.947 | 0.041 mm | 0.9968 |
| 3 | Artec Space Spider — Caleb | 0.9496 | 0.885 | 0.049 mm | 0.9966 |
| 4 | CT Scanner — Anon | 0.9477 | 0.915 | 0.048 mm | 0.9971 |
| 5 | Creality RaptorX — Digital Innovation Lab | 0.9394 | 0.879 | 0.055 mm | 1.0013 |
| 6 | Creality Raptor — RhiffSta | 0.9370 | 0.873 | 0.061 mm | 1.0003 |
| 7 | MatterAndForm THREE — Jordan McCain | 0.9342 | 0.827 | 0.060 mm | 1.0007 |
| 8 | OpenScan Classic + Daheng 21mpx — OpenScan_Thomas | 0.9334 | 0.858 | 0.063 mm | 0.9997 |
| 9 | Creality Raptor — Stefan \| CNCKitchen | 0.9315 | 0.822 | 0.063 mm | 1.0008 |
| 10 | OpenScan Classic with Daheng 6mpx — OpenScan_Thomas | 0.9307 | 0.837 | 0.066 mm | 0.9972 |

The full 42-row rankings (both metrics, both regions) are below, and the raw numbers are in
[`data/scores_head_front.json`](data/scores_head_front.json) and
[`data/scores_sword.json`](data/scores_sword.json).

## How the scores are computed

For each scan:

1. **Registration** — whole-object FPFH + RANSAC, then a robust symmetric point-to-plane fit
   with 7 degrees of freedom (rotation, translation, uniform **scale**). The fitted scale is
   reported per row (1.000 = the scanner reproduced the CAD size).
2. **Local refinement** — a rigid point-to-plane ICP on the region only, so a scan that is bent
   elsewhere is not penalised on the head.
3. **Region of interest** — a fixed box in *reference* coordinates:
   - `head_front`: x 113–137, y 95–106, z 42–62 mm — face, horns, helmet front, raised fist.
     The back of the head is excluded because print supports can remain on the scanned object.
   - `sword`: x 97–111, y 93–114, z 24–39 mm — the axe-bladed sword and its grip.
4. **Metrics** inside the box:
   - **Volumetric IoU** — 0.1 mm voxel grid, occupancy from the generalised winding number
     (works on holey / open scans): `IoU = V(intersection) / V(union)`.
   - **F-score @ 0.1 mm** — precision = share of scan surface within 0.1 mm of the CAD,
     recall = share of CAD surface within 0.1 mm of the scan, F = 2PR/(P+R). Holes cost recall.
   - **Chamfer** — symmetric mean surface distance; **scale** — fitted uniform scale.

### IoU in pictures

IoU compares two solids: the **intersection** (material inside both CAD and scan) and the
**union** (material inside either). `IoU = V(intersection) / V(union)`.

![IoU explained: intersection and union for the top 3](figures/iou_explain_head_front.png)

![Intersection and union solids, coloured by deviation](figures/iou_models_head_front.png)

Surfaces are taken from the real CAD and scan faces: grey follows the CAD, **blue** is where the
scan cuts inside the CAD (missing material), **red** where it bulges outside (extra material).
For the top three, the loss is dominated by a thin red shell (the resin print is slightly fatter
than the CAD) rather than by missing geometry.

## Full rankings (all 42 scans, IoU order)

Each row: scanner, shaded render of the region, deviation heat map, IoU / F@0.1 / Chamfer / scale.
Row 0 of every image is the CAD reference scored against itself.

### Front of head — sorted by IoU

| Slice | Rows |
|---|---|
| 1 | #0–#6 |
| 2 | #7–#13 |
| 3 | #14–#20 |
| 4 | #21–#27 |
| 5 | #28–#34 |
| 6 | #35–#41 |
| 7 | #42 |

![Front of head IoU, slice 1](figures/previews/ranking_head_front_iou_all_s1.jpg)
![Front of head IoU, slice 2](figures/previews/ranking_head_front_iou_all_s2.jpg)
![Front of head IoU, slice 3](figures/previews/ranking_head_front_iou_all_s3.jpg)
![Front of head IoU, slice 4](figures/previews/ranking_head_front_iou_all_s4.jpg)
![Front of head IoU, slice 5](figures/previews/ranking_head_front_iou_all_s5.jpg)
![Front of head IoU, slice 6](figures/previews/ranking_head_front_iou_all_s6.jpg)
![Front of head IoU, slice 7](figures/previews/ranking_head_front_iou_all_s7.jpg)

Full image: [`figures/ranking_head_front_iou_all.png`](figures/ranking_head_front_iou_all.png)

### Front of head — sorted by F@0.1 mm

![Front of head F@0.1, slice 1](figures/previews/ranking_head_front_fscore_all_s1.jpg)
![Front of head F@0.1, slice 2](figures/previews/ranking_head_front_fscore_all_s2.jpg)
![Front of head F@0.1, slice 3](figures/previews/ranking_head_front_fscore_all_s3.jpg)
![Front of head F@0.1, slice 4](figures/previews/ranking_head_front_fscore_all_s4.jpg)
![Front of head F@0.1, slice 5](figures/previews/ranking_head_front_fscore_all_s5.jpg)
![Front of head F@0.1, slice 6](figures/previews/ranking_head_front_fscore_all_s6.jpg)
![Front of head F@0.1, slice 7](figures/previews/ranking_head_front_fscore_all_s7.jpg)

Full image: [`figures/ranking_head_front_fscore_all.png`](figures/ranking_head_front_fscore_all.png)

### Sword — sorted by IoU

![Sword IoU, slice 1](figures/previews/ranking_sword_iou_all_s1.jpg)
![Sword IoU, slice 2](figures/previews/ranking_sword_iou_all_s2.jpg)
![Sword IoU, slice 3](figures/previews/ranking_sword_iou_all_s3.jpg)
![Sword IoU, slice 4](figures/previews/ranking_sword_iou_all_s4.jpg)
![Sword IoU, slice 5](figures/previews/ranking_sword_iou_all_s5.jpg)
![Sword IoU, slice 6](figures/previews/ranking_sword_iou_all_s6.jpg)
![Sword IoU, slice 7](figures/previews/ranking_sword_iou_all_s7.jpg)

Full image: [`figures/ranking_sword_iou_all.png`](figures/ranking_sword_iou_all.png)

### Sword — sorted by F@0.1 mm

![Sword F@0.1, slice 1](figures/previews/ranking_sword_fscore_all_s1.jpg)
![Sword F@0.1, slice 2](figures/previews/ranking_sword_fscore_all_s2.jpg)
![Sword F@0.1, slice 3](figures/previews/ranking_sword_fscore_all_s3.jpg)
![Sword F@0.1, slice 4](figures/previews/ranking_sword_fscore_all_s4.jpg)
![Sword F@0.1, slice 5](figures/previews/ranking_sword_fscore_all_s5.jpg)
![Sword F@0.1, slice 6](figures/previews/ranking_sword_fscore_all_s6.jpg)
![Sword F@0.1, slice 7](figures/previews/ranking_sword_fscore_all_s7.jpg)

Full image: [`figures/ranking_sword_fscore_all.png`](figures/ranking_sword_fscore_all.png)

## Notes on individual scans

- **iPhone 15 Pro Max (Polycam LiDAR)** — the mesh has only ~1.5 k triangles (2–3 mm), so no
  alignment gets below ~0.8 mm median error; it is last on both regions (IoU 0.63 / 0.60).
  Its STL also contains the ground, so it was cropped to the reference bounding box before
  registration. The row carries a note in the ranking image.
- **Hexagon Absolute 85** — the uploaded file has holes around the face and horns; holes cost
  recall in F@0.1 but barely move IoU (the winding-number occupancy bridges them).
- **Revopoint Mini** — holes on the head reduce recall; where it has surface it is accurate.
- **Creality RaptorX / Raptor** and other structured-light scanners do relatively better on the
  thin sword blade than on the head.
- The fitted scale is 0.995–1.004 for all scans except the LiDAR scan (0.9465) and the
  CR-Scan Ferret (0.9796): the resin print is slightly larger than the CAD, which all
  scanners agree on.

## Repository layout

```
src/        scan_score.py, refine7.py   original scorer (registration + metrics)
            lumo_score.py               per-scan runner: full pipeline for one scan
            ref_self.py                 CAD reference vs itself (row 0)
            montage.py                  tall ranking PNG builder
            iou_explain.py, iou_models.py   intersection/union explanation figures
            get_names.py                names.json from data.yaml
            run_all.sh, make_rankings.sh    batch runners
data/       scores_head_front.json, scores_sword.json   all metrics per scan
            names.json, notes.json
figures/    ranking_*.png (full 2240 x 23330), iou_*.png, previews/ (README slices)
```

## Reproducing

```bash
git clone https://github.com/OpenScanEu/OpenScanBenchy.git
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt

REF=OpenScanBenchy/benchmarks/OpenScanBenchy/OpenScanBenchy_reference.stl
# scans are not in the upstream repo: download the 42 STL files listed in
# OpenScanBenchy/benchmarks/OpenScanBenchy/data.yaml into scans/
.venv/bin/python src/lumo_score.py "$REF" scans/<scan>.stl results    # one scan, both regions
.venv/bin/python src/ref_self.py "$REF" results_ref
bash src/make_rankings.sh
```

Data source: [OpenScanEu/OpenScanBenchy](https://github.com/OpenScanEu/OpenScanBenchy)
(CC-BY-4.0 / GPL-3.0 as stated in that repository). Scan models belong to their authors.
