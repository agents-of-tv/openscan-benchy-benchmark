#!/usr/bin/env python3
"""Build names.json from data.yaml: scan stem -> 'Scanner — by (pipeline)'."""
import json, os, yaml
d = yaml.safe_load(open("OpenScanBenchy/benchmarks/OpenScanBenchy/data.yaml"))
names = {}
for e in d["results"]:
    scanner = e["scanner"].strip()
    for sc in e["scans"]:
        by = (sc.get("by") or "").strip()
        for fn in sc.get("filename", []):
            stem = os.path.splitext(fn)[0]
            label = scanner if not by else f"{scanner} — {by}"
            names[stem] = label
# disambiguate the four iPhone pipelines and the two Zeiss/Atos-Q variants
for k, v in {
    "iphone15_pro_max_polycam_openscan": "iPhone 15 Pro Max (Polycam photo) — OpenScan_Thomas",
    "iphone15_pro_max_lidar_openscan": "iPhone 15 Pro Max (Polycam LiDAR) — OpenScan_Thomas",
    "iphone15_pro_max_lumaai_openscan": "iPhone 15 Pro Max (Luma AI) — OpenScan_Thomas",
    "iphone15_pro_max_openscancloud_openscan": "iPhone 15 Pro Max (OpenScanCloud) — OpenScan_Thomas",
    "zeiss_atos_q_mv100_anon": "Zeiss ATOS-Q (MV100) — Anon",
    "zeiss_atos_q_mv170_anon": "Zeiss ATOS-Q (MV170) — Anon",
}.items():
    names[k] = v
json.dump(names, open("names.json", "w"), indent=1, ensure_ascii=False)
print(len(names), "names")
