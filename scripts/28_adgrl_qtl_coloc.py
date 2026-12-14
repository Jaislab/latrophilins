"""ADGRL1-3 molecular QTLs and their colocalisation with GWAS traits (Open Targets Platform, GraphQL API v4).
For every variant that is a GTEx v8 sQTL or independent eQTL for ADGRL1/2/3 (scripts/23 tables), all Open Targets
credible sets containing it are collected. QTL credible sets whose molecular target is ADGRL1/2/3 (GTEx v10, eQTL
Catalogue, etc.) are kept, and their GWAS colocalisations (COLOC H4 and eCAVIAR CLPP, as computed by Open Targets)
are retrieved. Variant-level members (posterior probabilities) are kept for the figure (scripts/29).
Usage: python scripts/28_adgrl_qtl_coloc.py <qtl work dir> <out dir>"""
import sys, os, json, time, urllib.request
import pandas as pd
work, out = sys.argv[1:3]
OT = "https://api.platform.opentargets.org/api/v4/graphql"
GENES = {"ADGRL1", "ADGRL2", "ADGRL3"}


def gql(q, v=None):
    for i in range(5):
        try:
            r = urllib.request.Request(OT, data=json.dumps({"query": q, "variables": v or {}}).encode(), headers={"Content-Type": "application/json"})
            d = json.load(urllib.request.urlopen(r, timeout=120))
            if "errors" in d: raise RuntimeError(d["errors"])
            return d["data"]
        except urllib.error.HTTPError:
            time.sleep(3 * (i + 1))
    raise RuntimeError(q[:80])


QV = """query($v:String!){variant(variantId:$v){credibleSets(page:{index:0,size:200}){rows{studyLocusId studyType
  study{id projectId traitFromSource biosample{biosampleName} target{approvedSymbol}} variant{id rsIds}
  beta pValueMantissa pValueExponent}}}}"""
QC = """query($id:String!){credibleSet(studyLocusId:$id){locus(page:{index:0,size:500}){rows{variant{id rsIds} posteriorProbability}}
  colocalisation(page:{index:0,size:200}){rows{colocalisationMethod h4 clpp betaRatioSignAverage rightStudyType
  otherStudyLocus{studyLocusId study{id traitFromSource projectId} variant{id rsIds} beta pValueMantissa pValueExponent}}}}}"""

S = pd.read_csv(f"{work}/gtex_sqtl_adgrl.tsv", sep="\t"); E = pd.read_csv(f"{work}/gtex_eqtl_indep_adgrl.tsv", sep="\t")
var = sorted(set(S.variantId) | set(E.variantId))
cache = f"{work}/ot_variant_credsets.json"
C = json.load(open(cache)) if os.path.exists(cache) else {}
for v in var:
    if v in C: continue
    c, p, r, a, _ = v.split("_")
    d = gql(QV, {"v": f"{c[3:]}_{p}_{r}_{a}"})
    C[v] = (d["variant"] or {}).get("credibleSets", {}).get("rows", []) if d["variant"] else []
    json.dump(C, open(cache, "w"))
sets = {}
for v, rows in C.items():
    for x in rows:
        t = (x["study"].get("target") or {}).get("approvedSymbol")
        if x["studyType"] != "gwas" and t in GENES: sets[x["studyLocusId"]] = x
print("variants:", len(var), " ADGRL QTL credible sets:", len(sets))

cc = f"{work}/ot_qtl_coloc.json"
K = json.load(open(cc)) if os.path.exists(cc) else {}
for sid in sets:
    if sid not in K:
        K[sid] = gql(QC, {"id": sid})["credibleSet"]; json.dump(K, open(cc, "w"))

qrows, crows, lrows = [], [], []
for sid, x in sets.items():
    st = x["study"]; tr = st["traitFromSource"]
    qrows.append(dict(studyLocusId=sid, gene=st["target"]["approvedSymbol"], type=x["studyType"], project=st["projectId"],
                      tissue=(st.get("biosample") or {}).get("biosampleName"), feature=tr, lead=",".join(x["variant"]["rsIds"] or [x["variant"]["id"]]),
                      lead_id=x["variant"]["id"], beta=x["beta"], p=x["pValueMantissa"] * 10 ** x["pValueExponent"]))
    for m in K[sid]["locus"]["rows"]:
        lrows.append(dict(studyLocusId=sid, variant=m["variant"]["id"], rsid=",".join(m["variant"]["rsIds"] or []), pp=m["posteriorProbability"]))
    for c in K[sid]["colocalisation"]["rows"]:
        if c["rightStudyType"] != "gwas": continue
        o = c["otherStudyLocus"]
        crows.append(dict(studyLocusId=sid, method=c["colocalisationMethod"], h4=c["h4"], clpp=c["clpp"], beta_sign_agreement=c["betaRatioSignAverage"],
                          gwas_study=o["study"]["id"], gwas_trait=o["study"]["traitFromSource"], gwas_lead=",".join(o["variant"]["rsIds"] or [o["variant"]["id"]]),
                          gwas_beta=o["beta"], gwas_p=(o["pValueMantissa"] or 0) * 10 ** (o["pValueExponent"] or 0), gwas_studyLocusId=o["studyLocusId"]))
Q = pd.DataFrame(qrows); Co = pd.DataFrame(crows); Lc = pd.DataFrame(lrows)
M = Co.merge(Q, on="studyLocusId")
Q.to_csv(f"{out}/ot_adgrl_qtl_credible_sets.tsv", sep="\t", index=False)
M.sort_values("h4", ascending=False).to_csv(f"{out}/ot_adgrl_qtl_gwas_coloc.tsv", sep="\t", index=False)
Lc.to_csv(f"{work}/ot_adgrl_qtl_locus_members.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 60)
print(Q.groupby(["gene", "type", "project"]).size().to_string())
print(M[M.h4 >= 0.5].sort_values("h4", ascending=False)[["gene", "type", "project", "tissue", "feature", "gwas_trait", "gwas_lead", "h4", "clpp"]].to_string(index=False))
