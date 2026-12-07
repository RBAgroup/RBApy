#!/usr/bin/env python3
"""Replace protein ids in all XML files of an RBA model, according to a mapping file."""

# python 2/3 compatibility
from __future__ import division, print_function

# global imports
import argparse
import glob
import os
import re
from collections import defaultdict

import pandas

import rba


def read_location_separator(model_dir):
    """Return Macromolecule_location_separator from metadata.tsv of the model."""
    model = rba.RbaModel()
    model.get_metadata(os.path.join(model_dir, 'metadata.tsv'))
    separator = model.meta_data.get("Macromolecule_location_separator")
    if separator in [None, '', 'TBD', 'N/A']:
        raise UserWarning('No valid Macromolecule_location_separator found in {}.'
                          .format(os.path.join(model_dir, 'metadata.tsv')))
    return separator


def read_model_macromolecule_ids(proteins_file):
    """Return list of full macromolecule ids (protein id + separator + location) defined in proteins.xml."""
    with open(proteins_file, 'r') as input_stream:
        proteins = rba.xml.RbaProteins().from_file(input_stream)
    return [protein.id for protein in proteins.macromolecules]


def read_replacement_map(map_file, model_protein_ids):
    """
    Return dict {ORIGINAL: REPLACEMENT} restricted to protein ids of the model.
    When REPLACEMENT holds several ids separated by spaces, the first one is kept.
    Rows with empty REPLACEMENT or REPLACEMENT identical to ORIGINAL are ignored.
    """
    mapping = pandas.read_csv(map_file, sep=';', dtype=str)
    mapping.columns = [column.strip() for column in mapping.columns]
    for column in ['ORIGINAL', 'REPLACEMENT']:
        if column not in mapping.columns:
            raise UserWarning('Column {} missing in {} (found: {}).'
                              .format(column, map_file, ', '.join(mapping.columns)))
    mapping = mapping[['ORIGINAL', 'REPLACEMENT']].dropna()
    mapping = mapping.apply(lambda column: column.str.strip())
    # REPLACEMENT may contain several ids separated by spaces: keep the first one
    mapping['REPLACEMENT'] = mapping['REPLACEMENT'].str.split().str[0].fillna('')
    mapping = mapping[(mapping['REPLACEMENT'] != '')
                      & (mapping['REPLACEMENT'] != mapping['ORIGINAL'])
                      & (mapping['ORIGINAL'].isin(model_protein_ids))]
    mapping = mapping.drop_duplicates()

    ambiguous = mapping[mapping['ORIGINAL'].duplicated(keep=False)]
    if not ambiguous.empty:
        for original, rows in ambiguous.groupby('ORIGINAL'):
            print('ERROR: {} has several replacements: {}'
                  .format(original, ', '.join(rows['REPLACEMENT'])))
        raise UserWarning('Ambiguous mapping file, nothing written.')

    return dict(zip(mapping['ORIGINAL'], mapping['REPLACEMENT']))


def check_unique_final_ids(macromolecule_ids, replacements, separator):
    """
    Abort if two proteins of the model would end up with the same full id
    (protein id + separator + location). The same protein id in different
    locations is allowed.
    """
    final_to_originals = defaultdict(list)
    for macromolecule_id in macromolecule_ids:
        protein_id, sep, location = macromolecule_id.partition(separator)
        final_id = replacements.get(protein_id, protein_id) + sep + location
        final_to_originals[final_id].append(macromolecule_id)
    conflicts = {final: sorted(originals)
                 for final, originals in final_to_originals.items()
                 if len(originals) > 1}
    if conflicts:
        for final in sorted(conflicts):
            print('ERROR: {} would become {}'.format(', '.join(conflicts[final]), final))
        raise UserWarning('{} duplicated protein ids after replacement, nothing written.'
                          .format(len(conflicts)))


def replace_in_xml_files(xml_dir, replacements, separator, dry_run):
    """
    Replace ids in every XML file of xml_dir. An id is replaced only when it is a
    whole attribute-value prefix followed by the separator: "ORIGINAL<sep> -> "REPLACEMENT<sep>.
    Return dict {file name: number of replacements}.
    """
    originals = sorted(replacements, key=len, reverse=True)
    pattern = re.compile('"(' + '|'.join(re.escape(i) for i in originals) + ')(?='
                         + re.escape(separator) + ')')
    counts = {}
    for xml_file in sorted(glob.glob(os.path.join(xml_dir, '*.xml'))):
        with open(xml_file, 'r', encoding='utf-8', newline='') as input_stream:
            content = input_stream.read()
        new_content, n = pattern.subn(lambda match: '"' + replacements[match.group(1)], content)
        counts[os.path.basename(xml_file)] = n
        if n > 0 and not dry_run:
            with open(xml_file, 'w', encoding='utf-8', newline='') as output_stream:
                output_stream.write(new_content)
    return counts


def main():
    """
    Replace protein ids in all XML files of an RBA model.

    Protein ids are the prefixes (before Macromolecule_location_separator, read in
    metadata.tsv) of the macromolecule ids in proteins.xml. Only mapping rows whose
    ORIGINAL id is a protein id of the model are used. All *.xml files of the
    directory containing proteins.xml are updated in place; model_file_index.in,
    metadata.tsv and XML headers are left unchanged.

    Inputs:
        path to rba model to replace IDs in
        path to file (';' separated) specifying desired replacements of IDs
        (required columns: ORIGINAL (IDs present in model) REPLACEMENT (new ID to replace original one))
    """
    parser = argparse.ArgumentParser(description='Replace protein ids (gene prefix) in all XML files of an RBA model')
    parser.add_argument('model_dir', metavar='model-dir', type=str,
                        help='path to directory with model')
    parser.add_argument('replacement_map_path', metavar='replacement-map-path', type=str,
                        help='Path to map with gene ids (; separated, columns ORIGINAL and REPLACEMENT)')
    parser.add_argument('--dry-run', action='store_true',
                        help='Check and report replacements without writing any file')
    args = parser.parse_args()

    try:
        separator = read_location_separator(args.model_dir)

        model_file_index = rba.model.ModelFileIndex()
        model_file_index.read_from_file(os.path.join(args.model_dir, 'model_file_index.in'))
        proteins_file = os.path.join(args.model_dir, model_file_index.parameters['proteins'])
        macromolecule_ids = read_model_macromolecule_ids(proteins_file)
        model_protein_ids = set(i.split(separator)[0] for i in macromolecule_ids)

        replacements = read_replacement_map(args.replacement_map_path, model_protein_ids)
        print('Protein ids in model: {}'.format(len(model_protein_ids)))
        print('Protein ids to replace: {}'.format(len(replacements)))
        print('Protein ids without replacement: {}'.format(len(model_protein_ids) - len(replacements)))
        if not replacements:
            print('Nothing to replace.')
            return

        check_unique_final_ids(macromolecule_ids, replacements, separator)

        counts = replace_in_xml_files(os.path.dirname(proteins_file), replacements, separator, args.dry_run)
    except UserWarning as error:
        raise SystemExit(str(error))

    print('')
    print('Replacements per file{}:'.format(' (dry run, nothing written)' if args.dry_run else ''))
    for file_name, n in counts.items():
        print('  {}: {}'.format(file_name, n))


if __name__ == '__main__':
    main()
