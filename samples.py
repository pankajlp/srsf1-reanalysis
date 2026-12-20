#!/usr/bin/env python3
"""Parse the GSE325735 series metadata into out/samples.tsv.

One row per sample: GEO accession, library name (the S# used as the count-matrix
column), title, organism, source line, the characteristics fields, and the donor
age and passage that the submitters put in the description lines.
"""
import re, os

os.makedirs('out', exist_ok=True)
recs, cur = [], None
with open('data/GSE325735_series.txt', errors='ignore') as fh:
    for line in fh:
        line = line.rstrip('\n')
        if line.startswith('^SAMPLE'):
            if cur:
                recs.append(cur)
            cur = {'gsm': line.split('=')[1].strip(), 'char': [], 'desc': []}
        elif cur is None:
            continue
        elif line.startswith('!Sample_title'):
            cur['title'] = line.split('=', 1)[1].strip()
        elif line.startswith('!Sample_organism_ch1'):
            cur['org'] = line.split('=', 1)[1].strip()
        elif line.startswith('!Sample_source_name_ch1'):
            cur['source'] = line.split('=', 1)[1].strip()
        elif line.startswith('!Sample_characteristics_ch1'):
            cur['char'].append(line.split('=', 1)[1].strip())
        elif line.startswith('!Sample_description'):
            cur['desc'].append(line.split('=', 1)[1].strip())
if cur:
    recs.append(cur)

keys = ['cell line', 'cell type', 'genotype', 'treatment', 'batch', 'tissue',
        'age', 'sex', 'strain']
with open('out/samples.tsv', 'w') as out:
    out.write('\t'.join(['gsm', 'lib', 'title', 'org', 'source'] + keys +
                        ['donor_age', 'passage', 'desc_other']) + '\n')
    for r in recs:
        ch = {}
        for c in r['char']:
            if ':' in c:
                k, v = c.split(':', 1)
                ch[k.strip().lower()] = v.strip()
        lib = age = pas = ''
        other = []
        for d in r['desc']:
            m = re.match(r'Library name:\s*(\S+)', d)
            if m:
                lib = m.group(1)
                continue
            m = re.search(r'Donor age\s*(\d+)', d)
            if m:
                age = m.group(1)
            m = re.search(r'Passage\s*(\w+)', d)
            if m:
                pas = m.group(1)
            if not re.match(r'Library name|Donor age', d):
                other.append(d)
        out.write('\t'.join([r['gsm'], lib, r.get('title', ''), r.get('org', ''),
                             r.get('source', '')] +
                            [ch.get(k, '') for k in keys] +
                            [age, pas, '; '.join(other)[:60]]) + '\n')
print(f'wrote out/samples.tsv: {len(recs)} samples')
