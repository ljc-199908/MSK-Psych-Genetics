#!/usr/bin/env python3
"""Join frozen region nominations; no model fitting or P/q recomputation.

This helper is an implementation proposal. It has not been run against remote
output directories. Historical LAVA broker.exit is recorded, never synthesized.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


def rows(path):
    with Path(path).open(newline='', encoding='utf-8-sig') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_table(path, records):
    if not records:
        raise ValueError('No records for ' + str(path))
    with Path(path).open('x', encoding='utf-8', newline='') as handle:
        w = csv.DictWriter(handle, list(records[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(records)


def build(root, out):
    root, out = Path(root).resolve(), Path(out).resolve()
    if root not in out.parents:
        raise ValueError('Output must remain under scientific root')
    if out.exists():
        raise FileExistsError(out)
    lava = root/'polygenic_local/lava_joint48_v1/run_full_v1'
    bridge = root/'polygenic_local/factor_region_bridge'
    source = {
        'factor_map': bridge/'ALL5219_FACTOR_PLACO_FIXED_REGION_MAP.tsv',
        'factor_presence': bridge/'COMPLETE12x2495_CANDIDATE_PRESENCE.tsv',
        'factor_diagnosis_crosswalk': bridge/'FACTOR_TO_DIAGNOSIS48_INTERPRETATION_CROSSWALK.tsv',
        'lava_fdr': lava/'BIVAR_FDR.tsv',
        'loci': root/'references/LAVA_GRCh37_original_loci.locfile',
        'combine': lava/'COMBINE_RECEIPT.json',
        'export': lava/'EXPORT_RECEIPT.json',
        'prepared': lava/'prepared.json',
        'identity': lava/'IDENTITY.json',
        'LD22_receipt': root/'polygenic_local/factor_ld22_extension_v1/RUN_RECEIPT.json',
    }
    c, e, p, ident = [json.loads(source[k].read_text()) for k in ('combine','export','prepared','identity')]
    if c.get('status') != 'COMBINED' or e.get('terminal_shards') != 2495:
        raise ValueError('Formal LAVA terminal combination missing')
    if len({x.get('identity') for x in (c,e,p,ident)}) != 1 or not c.get('identity'):
        raise ValueError('LAVA identity mismatch')
    if c.get('bivar_rows') != 119760 or c.get('univ_rows') != 34930:
        raise ValueError('Unexpected frozen grid dimensions')

    boundaries = {}
    with source['loci'].open() as h:
        header = h.readline().split()
        assert header == ['LOC','CHR','START','STOP']
        for line in h:
            loc, ch, start, stop = line.split()
            if loc in boundaries:
                raise ValueError('Duplicate LOC')
            boundaries[loc] = (int(ch), int(start), int(stop))
    assert len(boundaries) == 2495

    presence = list(rows(source['factor_presence']))
    observed_presence = {(x['pair'],x['LOC']): int(x['frozen_candidate_records']) for x in presence}
    assert len(presence) == len(observed_presence) == 12*2495
    for x in presence:
        assert boundaries[x['LOC']] == tuple(int(x[k]) for k in ('CHR','START','STOP'))
    grouped = defaultdict(list)
    factor_map = list(rows(source['factor_map']))
    assert len(factor_map) == 5219
    for x in factor_map:
        ch, start, stop = boundaries[x['LOC']]
        assert (int(x['CHR37']),int(x['LOC_START']),int(x['LOC_STOP'])) == (ch,start,stop)
        assert start <= int(x['BP37']) <= stop
        grouped[x['pair'],x['LOC']].append(x)
    for key, value in observed_presence.items():
        assert len(grouped.get(key, [])) == value
    noms = []
    for (pair, loc), rr in sorted(grouped.items(),key=lambda z:(int(z[0][1]),z[0][0])):
        ch, start, stop = boundaries[loc]
        # Minimum of existing P values is a descriptive field, not a new test.
        best = min(rr,key=lambda x:float(x['FROZEN_PLACO_P_DIRECT_STRICT']))
        noms.append(dict(LOC=loc,CHR37=ch,START37=start,STOP37=stop,
            layer='factor12',nomination='FROZEN_PLACO',pair=pair,
            frozen_record_count=len(rr),source_P=best['FROZEN_PLACO_P_DIRECT_STRICT'],
            source_q='',effect='',direction=';'.join(sorted({x['canonical_direction'] for x in rr})),
            source_row_definition='min existing strict PLACO P within nominated pair-region; all source SNPs retained separately',
            pain_conditioned_SNP_test=False))

    sig = []
    states, seen = Counter(), set()
    for x in rows(source['lava_fdr']):
        key = x['LOC'],x['pair']
        if key in seen:
            raise ValueError('Duplicate LAVA pair-region')
        seen.add(key); states[x['status']] += 1
        assert boundaries[x['LOC']] == tuple(int(x[k]) for k in ('CHR','START','STOP'))
        if x['status'] != 'BIVARIATE_ESTIMATED':
            continue
        q = float(x['q_48_family'])
        if not math.isfinite(q):
            raise ValueError('Invalid existing q value')
        if q >= .05:
            continue
        sig.append(x)
        ch, start, stop = boundaries[x['LOC']]
        rho = float(x['rho'])
        noms.append(dict(LOC=x['LOC'],CHR37=ch,START37=start,STOP37=stop,
            layer='diagnosis48',nomination='EXISTING_LAVA_Q48_LT_0.05',pair=x['pair'],
            frozen_record_count=1,source_P=x['bivar_p'],source_q=x['q_48_family'],
            effect=x['rho'],direction='positive' if rho>0 else 'negative' if rho<0 else 'zero',
            source_row_definition='exact saved LAVA bivariate result and existing family q',
            pain_conditioned_SNP_test=False))
    assert len(seen) == 119760
    fp = {x['LOC'] for x in factor_map}
    lp = {x['LOC'] for x in sig}
    union = fp | lp
    byloc = defaultdict(list)
    for n in noms:
        byloc[n['LOC']].append(n)
    universe=[]
    for loc in sorted(union,key=int):
        rr=byloc[loc]; fr=[x for x in rr if x['layer']=='factor12'];lr=[x for x in rr if x['layer']=='diagnosis48']
        ch, start, stop=boundaries[loc]
        universe.append(dict(LOC=loc,CHR37=ch,START37=start,STOP37=stop,
            nomination_source='BOTH' if fr and lr else 'PLACO_ONLY' if fr else 'LAVA_ONLY',
            factor_pair_regions=len(fr),frozen_factor_records=sum(x['frozen_record_count'] for x in fr),
            factor_pairs=';'.join(sorted(x['pair'] for x in fr)),
            diagnosis_pair_regions=len(lr),diagnosis_pairs=';'.join(sorted(x['pair'] for x in lr)),
            diagnosis_positive=sum(x['direction']=='positive' for x in lr),
            diagnosis_negative=sum(x['direction']=='negative' for x in lr),
            MHC_overlap=(ch==6 and start<=35000000 and stop>=25000000),
            region_data_state='PENDING_REGIONAL_INPUT_EXTRACTION',
            interpretation='shared extraction window; factor and diagnostic estimands remain separate; no causal/fine-mapping claim'))
    # Historical process exit is recorded separately from the verified scientific
    # terminal files. This does not create or change any old broker receipt.
    broker_history=[]
    for attempt in sorted((lava/'attempts').iterdir()):
        if attempt.is_dir():
            f=attempt/'broker.exit'
            broker_history.append({'attempt':str(attempt),'broker_exit':f.read_text().strip() if f.is_file() else None})
    receipt={'status':'COMPLETE_FROZEN_REGION_NOMINATION_JOIN','at_utc':datetime.now(timezone.utc).isoformat(),
        'new_P_q_computed':False,'new_model_fit':False,
        'LAVA_identity':c['identity'],'historical_broker_exit_records':broker_history,
        'factor_regions':len(fp),'diagnosis_regions':len(lp),'intersection':len(fp&lp),'union':len(union),
        'factor_records':len(factor_map),'factor_pair_regions':len(grouped),'diagnosis_pair_regions':len(sig),
        'nominations':len(noms),'LAVA_all_status_counts':dict(states),
        'source_paths':{k:str(v) for k,v in source.items()},
        'source_sha256':{k:digest(v) for k,v in source.items()}}
    out.mkdir(parents=True,exist_ok=False)
    write_table(out/'REGION_UNIVERSE.tsv',universe)
    write_table(out/'REGION_NOMINATIONS.tsv',sorted(noms,key=lambda x:(int(x['LOC']),x['layer'],x['pair'])))
    write_table(out/'FROZEN_PLACO_RECORDS.tsv',factor_map)
    write_table(out/'FROZEN_LAVA_SIGNIFICANT_RECORDS.tsv',sig)
    receipt['output_sha256']={f.name:digest(f) for f in out.glob('*.tsv')}
    with (out/'RUN_RECEIPT.json').open('x') as h:json.dump(receipt,h,ensure_ascii=False,indent=2)
    return receipt


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',required=True);ap.add_argument('--out',required=True)
    aa=ap.parse_args();print(json.dumps(build(aa.root,aa.out),ensure_ascii=False,indent=2))
