# RECONSTRUCTED FOR REPRODUCTION: the published speed_k/Snakefile calls benchmarks/jsonprint.py,
# which is not in the repository (benchmarks/ is git-ignored). Columns are those read by
# R/speed_k.Rmd: k, Type, time (seconds, from the snakemake benchmark JSON files).
import glob, json, re
print("k\tType\ttime")
for f in sorted(glob.glob("*.json")):
    m = re.match(r"(index|quant)\.(\d+)\.json$", f)
    if m:
        t = json.load(open(f))["wall_clock_times"]["s"][0]
        print("%s\t%s\t%s" % (m.group(2), m.group(1), t))
