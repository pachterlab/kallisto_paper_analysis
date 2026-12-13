# RECONSTRUCTED FOR REPRODUCTION. The published rule `bgi_samples` runs R/get_samp_a.R, which
# sources R/seqc_helpers.R -- a file that is not in the repository -- and needs the SRAdb
# SQLite dump. This script produces the same output files (metadata/A/BGI/<rep>/runs.txt, one
# SRA run accession per line) using the same selection as get_samp_a.R: study SRP025982,
# titles matching ILM_BGI_A_[1-4]_, grouped by replicate. Run table source: ENA filereport.
import csv, io, os, re, sys, urllib.request
URL = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP025982&result=read_run"
       "&fields=run_accession,sample_title&format=tsv")
import time
for attempt in range(6):          # the ENA portal API intermittently answers HTTP 500 / times out
    try:
        txt = urllib.request.urlopen(URL, timeout=300).read().decode()
        break
    except Exception as e:
        sys.stderr.write("ENA request failed (%s), retrying\n" % e)
        time.sleep(30)
else:
    sys.exit("could not fetch the ENA run table")
reps = {}
for r in csv.DictReader(io.StringIO(txt), delimiter="\t"):
    m = re.match(r"SEQC_ILM_BGI_A_([1-4])_", r["sample_title"])
    if m:
        reps.setdefault(m.group(1), []).append(r["run_accession"])
for rep, runs in sorted(reps.items()):
    d = os.path.join("metadata", "A", "BGI", rep)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "runs.txt"), "w") as out:
        out.write("\n".join(sorted(runs)) + "\n")
    sys.stderr.write("rep %s: %d runs\n" % (rep, len(runs)))
