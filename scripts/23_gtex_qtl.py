"""Genetic regulation of ADGRL1-3 isoforms: GTEx v8 sQTLs + independent eQTLs (GTEx API v2), mapped to the
short-isoform region, then each lead variant looked up in Open Targets credible sets (GWAS / QTL).

ADGRL2-212 C-terminal region (hg38, + strand): 212 starts at 81979889 (exon 81979869-81979960), carries the 45-bp
cassette (81980795-81980839) and the 18-bp micro-exon (81987869-81987886). LeafCutter introns are reported as
<donor exon end>:<acceptor exon start>.
Usage: python scripts/23_gtex_qtl.py <work_dir> <out_dir>"""
import sys, os, json, time, urllib.request
import pandas as pd
work, out = sys.argv[1:3]
A = "https://gtexportal.org/api/v2/association"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
G = {"ADGRL1": "ENSG00000072071.16", "ADGRL2": "ENSG00000117114.19", "ADGRL3": "ENSG00000150471.16"}
INTRON_NOTE = {  # from Ensembl 88 (GENCODE v26) models
    "81306509:81445021": "5' UTR exon1->exon2 alt acceptor (-15 bp; full-length 5' end)",
    "81979960:81981808": "skips 45-bp C-terminal cassette (inside 212 region; downstream of 212 start exon)",
    "81985355:81986901": "constitutive 212 C-terminal intron",
    "81988426:81990391": "internal first exon 81988392-81988426 (ADGRL2 processed transcript, C-tail TSS)",
}

def get_json(url, data=None):
    for i in range(5):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if data else {})
            return json.load(urllib.request.urlopen(req, timeout=120))
        except Exception:
            time.sleep(5 * (i + 1))
    raise RuntimeError(url)

def pages(url):
    rows, p = [], 0
    while True:
        d = get_json(f"{url}&itemsPerPage=1000&page={p}"); rows += d["data"]; p += 1
        if p >= d["paging_info"]["numberOfPages"]: return rows

f_s, f_e = f"{work}/gtex_sqtl_adgrl.tsv", f"{work}/gtex_eqtl_indep_adgrl.tsv"
if not os.path.exists(f_s):
    for f, ep in [(f_s, "singleTissueSqtl"), (f_e, "independentEqtl")]:
        pd.DataFrame([r for gid in G.values() for r in pages(f"{A}/{ep}?gencodeId={gid}&datasetId=gtex_v8")]).to_csv(f, sep="\t", index=False)
S, E = pd.read_csv(f_s, sep="\t"), pd.read_csv(f_e, sep="\t")
S["intron"] = S.phenotypeId.str.split(":").str[1:3].str.join(":")
lead = (S.sort_values("pValue").groupby(["geneSymbol", "intron", "tissueSiteDetailId"]).head(1)
        .assign(kind="sQTL", n_sig_variants=lambda d: d.apply(lambda r: ((S.geneSymbol == r.geneSymbol) & (S.intron == r.intron)
                & (S.tissueSiteDetailId == r.tissueSiteDetailId)).sum(), axis=1)))
lead["note"] = lead.intron.map(INTRON_NOTE).fillna("")
E = E.assign(kind="eQTL (independent, rank " + E["rank"].astype(str) + ")", intron="", note="", n_sig_variants=pd.NA)
L = pd.concat([lead, E])[["geneSymbol", "kind", "tissueSiteDetailId", "intron", "note", "snpId", "variantId", "pValue", "nes", "n_sig_variants"]]

Q = """query($v:String!){variant(variantId:$v){credibleSets(page:{index:0,size:200}){rows{
  study{studyType traitFromSource projectId} pValueMantissa pValueExponent beta}}}}"""
cache = f"{work}/ot_credsets.json"
C = json.load(open(cache)) if os.path.exists(cache) else {}
for v in L.variantId.unique():
    if v in C: continue
    c, p, r, a, _ = v.split("_"); vid = f"{c[3:]}_{p}_{r}_{a}"
    d = get_json(OT, json.dumps({"query": Q, "variables": {"v": vid}}).encode())
    C[v] = ((d.get("data") or {}).get("variant") or {}).get("credibleSets", {}).get("rows", []) if d.get("data", {}).get("variant") else []
json.dump(C, open(cache, "w"))
def summ(v, typ):
    r = [x for x in C.get(v, []) if (x["study"]["studyType"] == "gwas") == (typ == "gwas")]
    r = sorted(r, key=lambda x: x["pValueExponent"] + __import__("math").log10(x["pValueMantissa"]))
    return "; ".join(f'{x["study"]["traitFromSource"][:60]} (p={x["pValueMantissa"]:.1f}e{x["pValueExponent"]})' for x in r[:6])
L["OT_gwas_credible_sets"] = L.variantId.map(lambda v: summ(v, "gwas"))
L["OT_qtl_credible_sets"] = L.variantId.map(lambda v: summ(v, "qtl"))
L.sort_values(["geneSymbol", "kind", "pValue"]).to_csv(f"{out}/gtex_adgrl_qtl_gwas.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 90)
print(L[L.OT_gwas_credible_sets != ""][["geneSymbol", "kind", "tissueSiteDetailId", "intron", "snpId", "OT_gwas_credible_sets"]].to_string())
print(L[L.kind == "sQTL"][["geneSymbol", "tissueSiteDetailId", "intron", "snpId", "pValue", "nes", "note"]].to_string())
