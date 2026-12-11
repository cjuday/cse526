"""Select five small DNA alignments from the Phyla TreeBASE benchmark archive."""
import hashlib
import io
import json
import urllib.request
import zipfile
from pathlib import Path

from Bio import SeqIO


SOURCE_URL = 'https://dataverse.harvard.edu/api/access/datafile/11564367'
ARCHIVE_MD5 = 'f633e625cd6a43f8d0d2a6ffab420fc8'


def main():
    data = Path(__file__).parent / 'data'
    archive_path = data / 'downloads/treebase_benchmark.zip'
    archive_path.parent.mkdir(parents=True, exist_ok=True)
    if not archive_path.exists():
        urllib.request.urlretrieve(SOURCE_URL, archive_path)
    archive_bytes = archive_path.read_bytes()
    if hashlib.md5(archive_bytes).hexdigest() != ARCHIVE_MD5:
        raise ValueError('Archive differs from the recorded Dataverse file version.')
    output = data / 'biological'
    originals = data / 'originals'
    output.mkdir(exist_ok=True)
    originals.mkdir(exist_ok=True)
    selected = []
    studies = set()
    with zipfile.ZipFile(archive_path) as archive:
        for entry in sorted(archive.namelist()):
            if not entry.endswith('.fa'):
                continue
            raw = archive.read(entry)
            records = list(SeqIO.parse(io.StringIO(raw.decode()), 'fasta'))
            if not 5 <= len(records) <= 12:
                continue
            sequences = [str(record.seq).upper() for record in records]
            if len(set(map(len, sequences))) != 1:
                continue
            if any(set(sequence) - set('ACGTRYSWKMBDHVN-?') for sequence in sequences):
                continue
            columns = [i for i in range(len(sequences[0]))
                       if all(sequence[i] in 'ACGT' for sequence in sequences)]
            if not 100 <= len(columns) <= 700:
                continue
            stem = Path(entry).stem.replace(':', '_').replace('_processed', '')
            study = stem.split('Taxa')[0]
            if study in studies:
                continue
            if len({record.id for record in records}) != len(records):
                continue
            studies.add(study)
            (originals / f'{stem}.fa').write_bytes(raw)
            fasta = ''.join(f'>{record.id}\n' + ''.join(sequence[i] for i in columns) + '\n'
                            for record, sequence in zip(records, sequences))
            prepared_path = output / f'{stem}.fasta'
            prepared_path.write_text(fasta, encoding='utf-8')
            tree_entry = entry.replace('/sequences/', '/trees/').replace('_processed.fa', '_processed_tree.nh')
            tree_file = None
            if tree_entry in archive.namelist():
                tree_file = f'{stem}_reference.nwk'
                (originals / tree_file).write_bytes(archive.read(tree_entry))
            selected.append({'name': stem, 'archive_entry': entry, 'sequences': len(records),
                             'input_columns': len(sequences[0]), 'retained_columns': columns,
                             'columns': len(columns), 'original_sha256': hashlib.sha256(raw).hexdigest(),
                             'prepared_sha256': hashlib.sha256(prepared_path.read_bytes()).hexdigest(),
                             'outgroup': None, 'reference_tree': tree_file})
            if len(selected) == 5:
                break
    if len(selected) != 5:
        raise ValueError('Archive did not contain five suitable DNA alignments.')
    manifest = {'source_url': SOURCE_URL,
                'source_instructions': 'https://github.com/mims-harvard/Phyla',
                'source_file_id': 11564367, 'release': 'Dataverse file version 1, published 2025-05-24',
                'access_date': '2026-12-11', 'archive_md5': ARCHIVE_MD5,
                'archive_sha256': hashlib.sha256(archive_bytes).hexdigest(),
                'dataset_doi': 'https://doi.org/10.7910/DVN/RKZWLQ',
                'license': 'CC0-1.0',
                'license_record': 'source_metadata.json (published dataset version 1.0)',
                'selection': 'Lexicographic archive order; five distinct studies; 5–12 sequences; 100–700 shared canonical DNA columns.',
                'processing': 'Use supplied equal-length processed sequences; uppercase; retain columns canonical in every sequence. No realignment or outgroup rooting performed.',
                'labels': 'Original FASTA identifiers retained. Reference trees are source reconstructions, not confirmed evolutionary truth.',
                'limitation': 'Distinct study IDs do not establish independent gene families or verified homology. Family metadata and original alignment methods require further curation.',
                'datasets': selected}
    (data / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    for item in selected:
        print(item['name'], item['sequences'], item['columns'])


if __name__ == '__main__':
    main()
