"""Audit the paired records; regenerate the tables without a PDE solve."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2] / "results"
MODELS = {"SS":"SS", "NSS1":r"NSS ($\beta=1$)", "NSS2":r"NSS ($\beta=2$)", "PFC":"PFC"}
SETTINGS = ["Fixed","Secant only","Prediction only","Both"]
SIZES = [64,128,256]
STEPS = [2,50,100]

def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

def save(path, keys, rows):
    with path.open("w",newline="") as stream:
        out = csv.writer(stream)
        out.writerow(keys)
        out.writerows(rows)

def table(path, align, head, rows):
    with path.open("w", encoding="ascii") as stream:
        print(r"\begin{tabular}{@{}"+align+r"@{}}\hline", file=stream)
        for row in (head,[],*rows,[]):
            print(" & ".join(map(str,row))+r" \\" if row else r"\hline",file=stream)
        print(r"\end{tabular}", file=stream)

def histories(source, target):
    manifest = []
    for m in MODELS:
        for n in SIZES:
            folder = source / f"{m}_{n}"
            record = folder / "generate.json"
            checks = json.loads(record.read_text())["fields"] if record.exists() else {}
            for name in ("parameters.txt", *(f"{j}.bin" for j in STEPS)):
                path = folder / name
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                if name.endswith(".bin") and record.exists():
                    assert checks[name] == digest
                manifest.append(digest + "  " + path.relative_to(source).as_posix())
    text = "\n".join(manifest)+"\n"
    if target.exists():
        assert target.read_text()==text, "Input history mismatch"
    else:
        target.write_text(text,encoding="ascii")

def ablation(src,out):
    raw = read(src/"paired.csv")
    data = {(r['model'],int(r['N']),int(r['j']),int(r['setting']),int(r['repeat'])):r for r in raw}
    assert len(data)==len(raw)==720
    for (m,n,j,v,r),row in data.items():
        assert int(row["position"])==(v-r)%4
        assert int(row["accepted"]) and int(row["first"])==int(row["k"])
        assert 0<=float(row["R_h"])<=1e-8 and 0<float(row["seconds"])
        assert float(row["scale"])>=1 and abs(float(row["internal"])/float(row["scale"])-float(row["R_h"]))<1e-14
        assert int(row["secant"])==v%2 and int(row["predictor"])==v//2
        assert row["k"]==data[m,n,j,v,1]["k"]
    summary,by_step,short,long=[],[],[],[]
    for key,title in list(MODELS.items())+[("All","All")]:
        ids=[(m,n,j) for m in MODELS if key in ("All",m) for n in SIZES for j in STEPS]
        totals=[]
        for v,setting in enumerate(SETTINGS):
            def values(a,col,r,cast):
                return [cast(data[m,n,j,a,r][col]) for (m,n,j) in ids]
            counts=values(v,"k",1,int)
            totals.append(sum(counts))
            diffs=[a-b for a,b in zip(counts,values(v&2,"k",1,int))]
            paired=[sum(d<0 for d in diffs),diffs.count(0),sum(d>0 for d in diffs)]
            clocks=[1000*sum(values(v,"seconds",r,float)) for r in range(1,5)]
            avg=sum(counts)/len(ids)
            summary.append([key,setting,len(ids),sum(counts),avg,median(clocks),min(clocks),max(clocks),
                            *(paired if v%2 else [""]*3),
                            *([q/len(ids) for q in paired] if v%2 else [""]*3)])
            long.append([title if v==0 else "",setting,sum(counts),f"{avg:.2f}",f"{median(clocks):.1f}",
                         "/".join(map(str,paired)) if v%2 else "--"])
        if key=="All":
            short.append([])
        short.append([title,*totals])
        if key!="All":
            long.append([])
            for i,(m,n,j) in enumerate(ids):
                by_step.append([title if i==0 else "",n if j==2 else "",j,
                                *(int(data[m,n,j,v,1]["k"]) for v in range(4))])
            by_step.append([])
    save(out/"ablation.csv",
         ["model","setting","problems","sum","average","median_ms","min_ms","max_ms",
          "lower","same","higher","frac_lower","frac_same","frac_higher"],summary)
    table(out/"secant_ablation.tex","l|rrrr",["Model",*SETTINGS],short)
    table(out/"secant_details.tex","ll|rrrr",
          ["Model","Setting",r"$\sum k$",r"$\bar k$","ms",r"$-/0/+$"],long)
    table(out/"secant_steps.tex","lrr|rrrr",["Model","$N$","$j$",*SETTINGS],by_step[:-1])
    return data

def oracle(src,out,data):
    rows=read(src/"oracle.csv")
    assert len(rows)==384
    active=[r for r in rows if int(r["active"])]
    assert all(int(r["reliable"]) for r in active)
    for r in rows:
        b=data[r["model"],64,int(r["j"]),3,1]
        assert int(b["k"])==int(r["first"])
        if int(r["k"])+1<int(r["first"]):
            assert float(r["R_h"])>1e-8
        if int(r['k'])+1==int(r['first']):
            assert float(r["R_h"])<=1e-8 and abs(float(r["R_h"])-float(b["R_h"]))<1e-14
            assert abs(float(r['grid'])-float(b['grid']))<1e-13
    checked=[r for r in active if float(r["opt_error"])>float(r["cutoff"])]
    rows_out,tex=[],[]
    for key,title in list(MODELS.items())+[("All","All")]:
        stream=[r for r in active if key in ("All",r["model"])]
        standard=[r for r in checked if key in ("All",r["model"])]
        a,b,c=[sum(cmp(float(r["sec_error"]),float(r["old_error"])) for r in stream)
               for cmp in (float.__lt__,float.__eq__,float.__gt__)]
        suff=sum(int(v["sufficient"]) for v in stream)
        gaps=[median(abs(float(r[s])-float(r["opt"])) for r in stream) for s in ("old","secant")]
        ratios=[median(float(r[s]) for r in standard) for s in ("old_ratio","sec_ratio")]
        nums=[len(stream),a,b,c,suff]
        rows_out.append([key,*nums,*gaps,len(standard),*ratios,max(float(r["ref_residual"]) for r in stream),
                         max(float(r["opt_difference"]) for r in stream),
                         max(float(r["reference_gap"])/float(r["w_norm"]) for r in stream)])
        if key=="All":
            tex.append([])
        tex.append([title,len(stream),a,c,suff,*(f"{z:.3f}" for z in gaps)])
    save(out/"oracle_summary.csv",
         ["model","updates","lower","same","higher","sufficient","median_old_gap","median_sec_gap",
          "resolved_ratios","median_old_ratio","median_sec_ratio","max_ref_residual","max_opt_change",
          "max_gap_over_w"],rows_out)
    table(out/"secant_oracle.tex","l|rrrr|rr",
          ["Model","Count","Lower","Higher","Suff.",r"$s_{k-1}$",r"$s_k$"],tex)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=ROOT/"normalized"/"E14")
    parser.add_argument("--out",type=Path,default=ROOT/"normalized"/"E17")
    args=parser.parse_args()
    output=args.out/"analysis"
    output.mkdir(exist_ok=True,parents=True)
    histories(args.source,args.out/"histories.sha256")
    data=ablation(args.out,output)
    oracle(args.out,output,data)
    print((output/"secant_ablation.tex").read_text())
    print((output/"secant_oracle.tex").read_text())
