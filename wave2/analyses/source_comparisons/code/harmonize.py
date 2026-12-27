"""Full public-release harmonization with a fixed chr1 parser pilot."""
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

D = Path(__file__).resolve().parents[1]
G4 = D.parent / 'mrlap'
G5 = D.parent / 'pain_contrasts'
sys.path.insert(0, str(G4))
from defs import FREQ, HM, LDSC, LDPY, WEIGHTS

LD = Path('./references/public_inputs/LD_REFERENCE/eur_w_ld_chr')
SOURCES = {'M17': G5/'sources/ukb_m17.bgz', 'ICD_MDD': G5/'sources/ukb_icdmdd.txt',
           'KNEE_OA': G4/'inputs/KNEE_OA.sldsc.sumstats.gz',
           'MDD_noUKBB': G4/'inputs/MDD_noUKBB.sldsc.sumstats.gz'}
CASES = {'M17': (11497, 349697), 'ICD_MDD': (8276, 209308)}
PAIRS = {'Anchor': ('KNEE_OA', 'MDD_noUKBB'), 'A': ('M17', 'MDD_noUKBB'),
         'B': ('KNEE_OA', 'ICD_MDD'), 'C': ('M17', 'ICD_MDD')}
EXPECTED = {
    'M17': '67a156506864345b26dee3f333b42b9525a0a885833820241f51cfc61f7a0b28',
    'ICD_MDD': '3640f71ade7bef6f5dbde9a62174b5f54ac73cc97f10b593b440e352c8084afe',
    'MCP': '23ddcba4f2d6d8943dd12cd3a9b564df478c885d7f006e020b49b5d1dfa4e7f2'}
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
PALINDROMIC = {'AT', 'TA', 'CG', 'GC'}
MIN_SNPS = 200000

def save(path, data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)

def digest(path, methods):
    hashes = [hashlib.new(method) for method in methods]
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 << 20), b''):
            for h in hashes:
                h.update(block)
    return {h.name: h.hexdigest() for h in hashes}

def verify_sources():
    out = {}
    for name in EXPECTED:
        path = SOURCES.get(name, G5/'sources/ukb_mcp.gz')
        receipt = json.loads(Path(str(path) + '.receipt.json').read_text())
        assert path.stat().st_size == receipt['bytes'] and receipt['sha256'] == EXPECTED[name], name
        methods = ['sha256', 'md5'] if name == 'ICD_MDD' else ['sha256']
        observed = digest(path, methods) if name != 'MCP' else {}
        if observed:
            assert observed['sha256'] == EXPECTED[name], name
        if name == 'ICD_MDD':
            assert observed['md5'] == '0e263bd326830674f1a5493f52a6f645'
        out[name] = dict(path=str(path), bytes=receipt['bytes'], prior_receipt=receipt, reverified=observed)
    for name in ('KNEE_OA','MDD_noUKBB'):
        path = SOURCES[name]
        p = path.with_suffix('.json')
        out[name] = dict(path=str(path), bytes=path.stat().st_size,
                         frozen_input=digest(path, ['sha256']),
                         prior_receipt=json.loads(p.read_text()) if p.is_file() else None)
    save(D/'results/SOURCE_INTEGRITY.json', out)

def references(chromosomes):
    ids, positions, multiple = {}, {}, set()
    for c in chromosomes:
        with gzip.open(f'{WEIGHTS}{c}.l2.ldscore.gz', 'rt') as f:
            next(f)
            for line in f:
                ch, snp, bp, score = line.split()
                k = (int(ch),int(bp))
                ids[snp] = k
                if k in positions:
                    multiple.add(k)
                positions[k] = snp
    for k in multiple:
        positions.pop(k, None)
    alleles = {}
    with HM.open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            s = r['SNP']
            if s in ids:
                alleles[s] = (r['A1'].upper(),r['A2'].upper())
    regression = set()
    for c in chromosomes:
        assert Path(f'{FREQ}{c}.frq').is_file() or Path(f'{FREQ}{c}.frq.gz').is_file(), c
        with gzip.open(LD/f'{c}.l2.ldscore.gz','rt') as f:
            head = next(f).split()
            j = head.index('SNP')
            for line in f:
                s = line.split()[j]
                if s in ids:
                    regression.add(s)
    return ids, positions, alleles, regression

def orientation(a,b,x,y):
    if (a,b) == (x,y):
        return 'direct',1
    if (a,b) == (y,x):
        return 'swap',-1
    if (a.translate(COMPLEMENT),b.translate(COMPLEMENT)) == (x,y):
        return 'complement',1
    if (a.translate(COMPLEMENT),b.translate(COMPLEMENT)) == (y,x):
        return 'swap_complement',-1
    return '',0

def close_p(z, p, tol=0.02):
    if not math.isfinite(p) or not 0 <= p <= 1:
        return False
    p_ref = math.erfc(abs(z)/math.sqrt(2))
    if p < 1e-290 and p_ref < 1e-290:
        return True
    if not p or not p_ref:
        return False
    return abs(math.log(p) - math.log(p_ref)) <= tol

def harmonize(name, reference, pilot):
    ids, pos, alleles, regression = reference
    stats, excluded, kinds = Counter(), Counter(), Counter()
    data, seen, duplicates = {}, set(), set()
    scale_factor = None
    path = SOURCES[name]
    opener = path.open() if name == 'ICD_MDD' else gzip.open(path,'rt')
    with opener as stream:
        header = next(stream).split()
        j = {key: i for i,key in enumerate(header)}
        if name in CASES:
            n_case, n_ctrl = CASES[name]
            n_total = n_case + n_ctrl
            k = n_case / n_total
            scale_factor = 4*k*(1-k)
        for ii,line in enumerate(stream):
            if pilot and ii == 140000:
                break
            stats['source_rows_scanned'] += 1
            x = line.split()
            if len(x) != len(header):
                excluded['malformed'] += 1
                continue
            try:
                icd_ok = audit_icd(x, j, scale_factor, stats) if name == 'ICD_MDD' else True
                if name == 'M17':
                    parts = x[j['variant']].split(':')
                    if len(parts) != 4:
                        excluded['malformed_variant_key'] += 1
                        continue
                    ch, bp, b, a = parts
                    if not ch.isdigit() or not 1 <= int(ch) <= 22:
                        excluded['nonautosomal'] += 1
                        continue
                    key = (int(ch),int(bp))
                    s = pos.get(key)
                    if s is None:
                        excluded['no_unique_HM3_nonMHC_position'] += 1
                        continue
                elif name == 'ICD_MDD':
                    ch, bp, s, a, b = (x[j[k]] for k in ('chr','pos','rsid','A1','A2'))
                    if not ch.isdigit() or not 1 <= int(ch) <= 22:
                        excluded['nonautosomal'] += 1
                        continue
                    key = (int(ch),int(bp))
                else:
                    s, a, b = (x[j[k]] for k in ('SNP','A1','A2'))
                    key = None

                if s not in alleles:
                    excluded['no_reference_rsID_and_alleles'] += 1
                    continue
                stats['in_HM3_with_alleles'] += 1
                if s in seen:
                    duplicates.add(s)
                seen.add(s)
                if not icd_ok:
                    excluded['effect_SE_transformation_or_P_QC'] += 1
                    continue
                if key is not None and key != ids[s]:
                    excluded['build_coordinate_mismatch'] += 1
                    continue
                if s not in regression:
                    excluded['outside_joint_regression_reference'] += 1
                    continue
                a, b = a.upper(), b.upper()
                if a not in {'A','C','G','T'} or b not in {'A','C','G','T'} or a == b:
                    excluded['indel_non_biallelic_snv'] += 1
                    continue
                if a+b in PALINDROMIC:
                    excluded['palindromic'] += 1
                    continue
                category, sign = orientation(a,b,*alleles[s])
                if not sign:
                    excluded['allele_mismatch'] += 1
                    continue
                if name == 'M17':
                    n_complete = int(x[j['n_complete_samples']])
                    if not .9*n_total <= n_complete <= n_total:
                        excluded['n_complete_outside_range'] += 1
                        continue
                    if x[j['low_confidence_variant']].lower() != 'false':
                        excluded['low_confidence_variant'] += 1
                        continue
                    maf, ac = float(x[j['minor_AF']]), float(x[j['expected_case_minor_AC']])
                    if not .01 <= maf <= .5 or not math.isfinite(ac) or ac < 20:
                        excluded['maf_or_expected_case_AC'] += 1
                        continue
                    beta,se,tstat,p = (float(x[j[k]]) for k in ('beta','se','tstat','pval'))
                    if not math.isfinite(se) or se <= 0:
                        excluded['invalid_SE'] += 1
                        continue
                    z = beta / se
                    if not (math.isfinite(tstat) and abs(tstat-z) <= 1e-4*max(1,abs(z)) and close_p(z,p)):
                        excluded['beta_SE_tstat_or_P_QC'] += 1
                        continue
                    n = scale_factor*n_complete
                elif name == 'ICD_MDD':
                    freq, info = float(x[j['AlleleFreq']]),float(x[j['ImputationAccuracy']])
                    if not .01 <= freq <= .99 or not .8 <= info <= 1.000001:
                        excluded['imputation_or_maf'] += 1
                        continue
                    z = float(x[j['Beta']])/float(x[j['StandardError']])
                    n = scale_factor*n_total
                else:
                    z,n = (float(x[j[k]]) for k in ('Z','N'))
                if not math.isfinite(z) or not math.isfinite(n) or n <= 0:
                    excluded['nonfinite_Z_or_invalid_N'] += 1
                    continue
                data[s] = (z*sign,n,category)
                stats['passed_before_duplicate_removal'] += 1
            except (ValueError, OverflowError, ZeroDivisionError):
                excluded['invalid_numeric_field'] += 1
    del seen
    for s in duplicates:
        data.pop(s,None)
    for _,_,category in data.values():
        kinds[category] += 1
    ns = sorted(n for _,n,_ in data.values())
    mismatch = excluded['build_coordinate_mismatch'] / max(1, stats['in_HM3_with_alleles'])
    assert sum(excluded.values()) + stats['passed_before_duplicate_removal'] == stats['source_rows_scanned'], name
    result = dict(source=str(path), scope='first 140,000 rows with chr1 reference' if pilot else 'entire input',
                  headers=header, counters=dict(stats), first_failed_filter=dict(excluded),
                  orientation_counts=dict(kinds), duplicate_id_count=len(duplicates),
                  fit_rows=len(data), mismatch_fraction=mismatch, min_N=ns[0] if ns else None,
                  median_N=ns[len(ns)//2] if ns else None, max_N=ns[-1] if ns else None,
                  rows_discarded_post_QC=stats['source_rows_scanned']-len(data),
                  status='PASS' if len(data) >= (150 if pilot else MIN_SNPS) and mismatch < .005 else 'INPUT_HOLD')
    return data,result

def audit_icd(x,j,scale_factor,stats):
    stats['ICD_full_release_effect_audit_rows'] += 1
    try:
        beta,se,p,lbeta,lse = (float(x[j[k]]) for k in ('Beta','StandardError','P','TransformedLogOR','TransformedStandardError'))
        if not all(map(math.isfinite,(beta,se,p,lbeta,lse))) or min(se,lse) <= 0:
            stats['ICD_nonfinite_or_nonpositive_SE'] += 1
            return False
        factor = 4/scale_factor
        log_se_ok = math.isclose(lse, se*factor, rel_tol=.002)
        log_beta_ok = math.isclose(lbeta, beta*factor, rel_tol=.002, abs_tol=1e-10)
        z_ok = math.isclose(beta/se, lbeta/lse, rel_tol=.002, abs_tol=1e-5)
        p_ok = close_p(beta/se,p)
        if not (log_se_ok and log_beta_ok):
            stats['ICD_prevalence_scale_discordant'] += 1
        if not z_ok:
            stats['ICD_transformed_Z_discordant'] += 1
        if not p_ok:
            stats['ICD_reported_P_discordant'] += 1
        passed = log_se_ok and log_beta_ok and z_ok and p_ok
        if passed:
            stats['ICD_effect_audit_pass'] += 1
        return passed
    except (ValueError,OverflowError,ZeroDivisionError):
        stats['ICD_effect_audit_bad_field'] += 1
        return False

def write_eligible(name,data,refs):
    ids,_,alleles,_ = refs
    path = D/'inputs/eligible'/f'{name}.sumstats.gz'
    with gzip.open(path,'wt',compresslevel=3) as out:
        out.write('SNP\tA1\tA2\tZ\tN\n')
        for s in sorted(data,key=ids.__getitem__):
            z,n,_ = data[s]
            out.write(f'{s}\t{alleles[s][0]}\t{alleles[s][1]}\t{z:.12g}\t{n:.12g}\n')

def write_mask(path, mask, refs):
    ids,_,alleles,_ = refs
    with gzip.open(path,'wt',compresslevel=3) as out:
        out.write('SNP\tCHR\tBP\tA1\tA2\n')
        for s in sorted(mask,key=ids.__getitem__):
            ch,bp = ids[s]
            a,b = alleles[s]
            out.write(f'{s}\t{ch}\t{bp}\t{a}\t{b}\n')

def write_support(target, endpoint, mask):
    p = D/'inputs/eligible'/f'{endpoint}.sumstats.gz'
    target.mkdir(exist_ok=True,parents=True)
    n = 0
    with gzip.open(p,'rt') as f,gzip.open(target/f'{endpoint}.sumstats.gz','wt',compresslevel=3) as out:
        out.write(next(f))
        for row in f:
            if row.split('\t',1)[0] in mask:
                out.write(row)
                n += 1
    assert n==len(mask),(target,endpoint,n,len(mask))

def main(pilot):
    import resource
    if not pilot:
        verify_sources()
        (D/'inputs/eligible').mkdir(exist_ok=True)
    refs = references(range(1,2) if pilot else range(1,23))
    ids,positions,alleles,regression = refs
    qc,seen,zmax = {},{},{}
    for name in SOURCES:
        rows,qc[name] = harmonize(name,refs,pilot)
        seen[name] = set(rows)
        for snp,(z,_,_) in rows.items():
            if z*z > 80:
                zmax[snp] = max(z*z,zmax.get(snp,0))
        if not pilot:
            write_eligible(name,rows,refs)
        del rows
        print(name,qc[name]['fit_rows'],qc[name]['status'],resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    largest_N = max([x['max_N'] for x in qc.values() if x['max_N'] is not None],default=0)
    chi2_limit = max(80,.001*largest_N)
    extreme = {s for s,z2 in zmax.items() if z2 > chi2_limit}
    good = [k for k in SOURCES if qc[k]['status']=='PASS']
    common = set.intersection(*seen.values())-extreme
    pairs = {}
    shared = len(good)==4 and len(common)>=MIN_SNPS
    for label,(a,b) in PAIRS.items():
        intersect = seen[a] & seen[b]
        n_pre = len(intersect)
        intersect.difference_update(extreme)
        n_post = len(intersect)
        qualify = a in good and b in good and n_post>=MIN_SNPS
        mask_label = 'COMMON4' if shared else 'PAIR_SPECIFIC' if qualify else 'HOLD'
        pairs[label] = dict(first=a,second=b,intersection_pre_extreme=n_pre,
                            intersection_after_extreme=n_post,support_mode=mask_label,
                            common_used=len(common) if shared else n_post if qualify else 0)
        if not pilot and mask_label=='PAIR_SPECIFIC':
            target = D/'inputs'/label
            write_support(target,a,intersect)
            write_support(target,b,intersect)
            write_mask(target/'MASK.tsv.gz',intersect,refs)
        del intersect
    for k in SOURCES:
        qc[k]['removed_by_common_extreme_mask'] = len(seen[k] & extreme)
        qc[k]['common_output_rows'] = len(common)
    outcome = dict(reference_ld=str(LD),weights=str(WEIGHTS),reference_alleles=str(HM),g4_freq=str(FREQ),
                   reference_positions=len(positions),regression_reference=len(regression),chi2_limit=chi2_limit,
                   distinct_excluded_extreme=len(extreme),minimum_full_support=MIN_SNPS,
                   joint_support_traits=good,common_snps=len(common),common_pre_extreme=len(common)+sum(
                       s in extreme and all(s in seen[k] for k in SOURCES) for s in extreme),
                   common_used=shared,pairs=pairs,qc=qc,
                   harmonization_peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if pilot:
        outcome['status'] = 'PASS' if len(good)==4 and len(common)>=150 else 'PILOT_HOLD'
        order = sorted(common,key=ids.__getitem__)
        outcome['sorted_unique_reference_order'] = all(ids[s] <= ids[t] for s,t in zip(order,order[1:]))
        save(D/'results/PILOT.json',outcome)
        return 0 if outcome['status']=='PASS' else 2
    if shared:
        write_mask(D/'inputs/COMMON_SNP_KEY.tsv.gz',common,refs)
        for k in good:
            write_support(D/'inputs',k,common)
    else:
        for k in good:
            write_support(D/'inputs/endpoints',k,seen[k]-extreme)
    outcome['harmonization_peak_RSS_KiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    save(D/'results/HARMONIZATION.json',outcome)
    return 0

if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1]=='pilot'))
