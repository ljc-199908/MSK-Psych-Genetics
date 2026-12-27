import csv,gzip,json,math,sys
from pathlib import Path
from collections import Counter
D=Path(__file__).resolve().parent.parent
R=D.parent
G4=R/"mrlap"
sys.path.insert(0,str(G4))
from defs import WEIGHTS,HM
A=R.parent/"pain_inputs/A_pain/common_weight"
comp=str.maketrans("ACGT","TGCA")
valid={"A","C","G","T"}
pal={"AT","TA","CG","GC"}

def references():
    ids={}
    positions={}
    multi=set()
    for c in range(1,23):
        with gzip.open(f"{WEIGHTS}{c}.l2.ldscore.gz","rt") as f:
            next(f)
            for row in f:
                ch,s,b,_=row.split()
                k=(int(ch),int(b))
                ids[s]=k
                if k in positions:multi.add(k)
                positions[k]=s
    for k in multi:positions.pop(k)
    with HM.open() as f:
        reference={r["SNP"]:(r["A1"].upper(),r["A2"].upper()) for r in csv.DictReader(f,delimiter="\t") if r["SNP"] in ids}
    return ids,positions,reference

def orientation(a,b,x,y):
    if len(a)!=1 or len(b)!=1 or a not in valid or b not in valid or a==b or a+b in pal:return 0
    if (a,b) in [(x,y),(x.translate(comp),y.translate(comp))]:return 1
    if (a,b) in [(y,x),(y.translate(comp),x.translate(comp))]:return -1
    return 0

def original(path,reference):
    rows={}
    with gzip.open(path,"rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            key=r["SNP"]
            if key not in reference:continue
            flip=orientation(r["A1"].upper(),r["A2"].upper(),*reference[key])
            z,n=float(r["Z"]),float(r["N"])
            if flip and math.isfinite(z) and math.isfinite(n) and n>0:
                if key in rows:raise ValueError(f"Duplicate SNP in frozen input {path}")
                rows[key]=(z*flip,n)
    return rows
ASSET={"M17":"ukb_m17.bgz","ICD_MDD":"ukb_icdmdd.txt","MCP":"ukb_mcp.gz"}
def validate(role,refs):
    ids,positions,reference=refs
    source=D/"sources"/ASSET[role]
    if not source.is_file():return None,dict(role=role,status="PUBLIC_SOURCE_NOT_AVAILABLE")
    data={};seen=set();duplicate=set();co=Counter()
    text=source.open() if role=="ICD_MDD" else gzip.open(source,"rt")
    with text as f:
        header=next(f).split()
        slots={v:i for i,v in enumerate(header)}
        needs={"M17":{"variant","low_confidence_variant","n_complete_samples","expected_case_minor_AC","beta","se","tstat"},
               "ICD_MDD":{"rsid","chr","pos","A1","A2","Beta","StandardError","ImputationAccuracy","AlleleFreq"},
               "MCP":{"SNP","CHR","BP","ALLELE1","ALLELE0","INFO","A1FREQ","BETA","SE"}}[role]
        assert needs<=set(slots),header
        for line in f:
            co["source_rows"]+=1
            x=line.split()
            try:
                get=lambda k:x[slots[k]]
                if role=="M17":
                    c,b,ref,alt=get("variant").split(":")
                    if not c.isdigit():continue
                    k=(int(c),int(b))
                    s=positions.get(k)
                    if s not in reference:continue
                    co["matched_position"]+=1
                    n_complete=int(get("n_complete_samples"))
                    if get("low_confidence_variant").lower()!="false" or n_complete<.9*361194:continue
                    if float(get("expected_case_minor_AC"))<20:continue
                    if "minor_AF" in slots and float(get("minor_AF"))<.01:continue
                    n=4*(11497/361194)*(1-11497/361194)*n_complete
                    z=float(get("beta"))/float(get("se"))
                    t=float(get("tstat"))
                    if not math.isfinite(t) or abs(t-z)>1e-4*max(1,abs(z)):continue
                    a,other=alt,ref
                else:
                    if role=="ICD_MDD":
                        s=get("rsid")
                        if s not in reference:continue
                        k=int(get("chr")),int(get("pos"))
                        info,freq=float(get("ImputationAccuracy")),float(get("AlleleFreq"))
                        a,other=get("A1"),get("A2")
                        z=float(get("Beta"))/float(get("StandardError"))
                        n=4*8276*209308/(8276+209308)
                    else:
                        s=get("SNP")
                        if s not in reference:continue
                        k=int(get("CHR")),int(get("BP"))
                        info,freq=float(get("INFO")),float(get("A1FREQ"))
                        a,other=get("ALLELE1"),get("ALLELE0")
                        z=float(get("BETA"))/float(get("SE"))
                        n=387649
                    co["matched_rsid"]+=1
                    if k!=ids[s]:
                        co["build_coordinate_mismatch"]+=1
                        continue
                    if not(math.isfinite(info) and info>=.8 and math.isfinite(freq) and .01<=freq<=.99):continue
                sign=orientation(a.upper(),other.upper(),*reference[s])
                if not sign:
                    co["nonalignable_or_palindromic"]+=1
                    continue
                if not math.isfinite(z) or n<=0:continue
                if s in seen:duplicate.add(s)
                seen.add(s)
                data[s]=(sign*z,n)
            except (ValueError,IndexError,ZeroDivisionError):
                co["malformed_or_missing"]+=1
    for name in duplicate:data.pop(name,None)
    co["duplicated_retained_rsids_removed"]=len(duplicate)
    co["aligned_unique_HM3"]=len(data)
    if co["matched_rsid"] and co["build_coordinate_mismatch"]/co["matched_rsid"]>.005:
        return None,dict(role=role,status="COORDINATE_GATE_FAILED",counts=co)
    if len(data)<200000:
        return None,dict(role=role,status="SUPPORT_GATE_FAILED",counts=co)
    return data,dict(role=role,status="ADMITTED",counts=co,n_policy={
            "MCP":"Published quantitative N 387649",
            "M17":"Per-variant n_complete_samples times 4k(1-k) at published endpoint k",
            "ICD_MDD":"Endpoint 4 case control/(case+control)"}[role])

def pack(group,datasets,ref,min_n=200000):
    target=D/"inputs"/group
    target.mkdir(exist_ok=True)
    common=set.intersection(*(set(v) for v in datasets.values()))
    if len(common)<min_n:raise RuntimeError(f"{group}: only {len(common)} common HM3")
    order=sorted(common)
    for t,rows in datasets.items():
        path=target/(t+".sumstats.gz")
        if path.exists():raise FileExistsError(path)
        with gzip.open(path,"wt",compresslevel=3) as f:
            f.write("SNP\tA1\tA2\tZ\tN\n")
            for s in order:
                a,b=ref[s];z,n=rows[s]
                f.write(f"{s}\t{a}\t{b}\t{z:.16g}\t{n:.15g}\n")
    result=dict(status="ALIGNED_SAME_SUPPORT",SNPs=len(order),traits=list(datasets))
    (target/"INPUTS.json").write_text(json.dumps(result,indent=2)+"\n")
    return result

if __name__=="__main__":
    stage=sys.argv[1]
    refs=references()
    roles={"construct":["MCP"],"replication":["M17","ICD_MDD"]}[stage]
    blocks={}
    audits=[]
    for t in roles:
        block,row=validate(t,refs)
        audits.append(row)
        if block is not None:blocks[t]=block
    (D/"results"/(stage.upper()+"_QC.json")).write_text(json.dumps(audits,indent=2)+"\n")
    if len(blocks)!=len(roles):sys.exit(2)
    reference=refs[2]
    if stage=="construct":
        names=[("MSKai","MSK_MSKai"),("MSKbm","MSK_MSKbm"),("MSKdg","MSK_MSKdg"),
               ("F2","PSYCH_F2_SchizophreniaBipolar"),("F3","PSYCH_F3_Neurodevelopmental"),
               ("F4","PSYCH_F4_Internalizing"),("F5","PSYCH_F5_SubstanceUse"),("MIXED","PAIN_EUR")]
        frozen={dest:original(A/(src+".sumstats.gz"),reference) for dest,src in names}
    else:
        frozen={dest:original(G4/"inputs"/(src+".sldsc.sumstats.gz"),reference) for dest,src in [("KNEE","KNEE_OA"),("MDD","MDD_noUKBB")]}
    print(pack(stage,frozen|blocks,reference),flush=True)
