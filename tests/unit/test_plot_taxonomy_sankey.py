#!/usr/bin/env python3
"""
Unit tests for plot_taxonomy_sankey.py
"""

import unittest
import tempfile
import os
import sys
from pathlib import Path

# Add bin directory to path to import the script
bin_dir = Path(__file__).parent.parent.parent / "bin"
sys.path.insert(0, str(bin_dir))

import plot_taxonomy_sankey as plot_taxonomy_sankey


class TestParseTaxonomy(unittest.TestCase):
    """Test parse_taxonomy function"""

    def test_parse_complete_taxonomy(self):
        """Test parsing complete taxonomy string"""
        taxonomy_str = "Viruses;Heunggongvirae;Uroviricota;Caudoviricetes"
        levels = ['realm', 'kingdom', 'phylum', 'class']
        result = plot_taxonomy_sankey.parse_taxonomy(taxonomy_str, levels)
        self.assertEqual(result, ['Viruses', 'Heunggongvirae', 'Uroviricota', 'Caudoviricetes'])

    def test_parse_taxonomy_with_missing_levels(self):
        """Test parsing taxonomy with missing levels"""
        taxonomy_str = "Viruses;;Uroviricota;;Caudovirales"
        levels = ['realm', 'kingdom', 'phylum', 'class', 'order']
        result = plot_taxonomy_sankey.parse_taxonomy(taxonomy_str, levels)
        self.assertEqual(result[0], 'Viruses')
        self.assertEqual(result[1], 'unclassified_kingdom_Viruses')
        self.assertEqual(result[2], 'Uroviricota')
        self.assertIn('unclassified_class', result[3])
        self.assertEqual(result[4], 'Caudovirales')

    def test_parse_taxonomy_empty(self):
        """Test parsing empty taxonomy"""
        result = plot_taxonomy_sankey.parse_taxonomy("")
        self.assertEqual(result, [])

    def test_parse_taxonomy_na(self):
        """Test parsing NA taxonomy"""
        result = plot_taxonomy_sankey.parse_taxonomy("NA")
        self.assertEqual(result, [])

    def test_parse_taxonomy_unclassified_only(self):
        """Test parsing taxonomy with only 'unclassified'"""
        result = plot_taxonomy_sankey.parse_taxonomy("unclassified")
        self.assertEqual(result, ['Unclassified'])

    def test_parse_taxonomy_unclassified_case_insensitive(self):
        """Test parsing taxonomy with 'Unclassified' in different cases"""
        result1 = plot_taxonomy_sankey.parse_taxonomy("UNCLASSIFIED")
        result2 = plot_taxonomy_sankey.parse_taxonomy("UnClassified")
        self.assertEqual(result1, ['Unclassified'])
        self.assertEqual(result2, ['Unclassified'])

    def test_parse_taxonomy_url_encoded(self):
        """Test parsing URL-encoded taxonomy"""
        taxonomy_str = "Viruses%3BHeunggongvirae"
        result = plot_taxonomy_sankey.parse_taxonomy(taxonomy_str)
        self.assertIsInstance(result, list)

    def test_parse_taxonomy_trailing_empty(self):
        """Test parsing taxonomy with trailing empty and dash values"""
        taxonomy_str = "Viruses;Heunggongvirae;;-"
        result = plot_taxonomy_sankey.parse_taxonomy(taxonomy_str)
        self.assertEqual(len(result), 2)

    def test_parse_taxonomy_first_level_empty(self):
        """Test parsing taxonomy with empty first level"""
        taxonomy_str = ";Heunggongvirae;Uroviricota"
        levels = ['realm', 'kingdom', 'phylum']
        result = plot_taxonomy_sankey.parse_taxonomy(taxonomy_str, levels)
        self.assertEqual(result[0], 'Unclassified')

    def test_parse_taxonomy_lineage_reverted(self):
        """Test parsing taxonomy with reverted lineage"""
        taxonomy_str = "Caudoviricetes;Uroviricota;Heunggongvirae;Viruses"
        levels = ['realm', 'kingdom', 'phylum', 'class']
        result = plot_taxonomy_sankey.parse_taxonomy(taxonomy_str, levels, lineage_reverted=True)
        self.assertEqual(result[0], 'Viruses')
        self.assertEqual(result[-1], 'Caudoviricetes')


class TestBuildSankeyData(unittest.TestCase):
    """Test build_sankey_data function"""

    def test_build_sankey_simple(self):
        """Test building Sankey data with simple taxonomy"""
        taxonomy_list = [
            (10, ['Viruses', 'Heunggongvirae']),
            (5, ['Viruses', 'Duplodnaviria'])
        ]
        nodes, links = plot_taxonomy_sankey.build_sankey_data(taxonomy_list)

        self.assertIn('All sequences', nodes)
        self.assertIn('Viruses', nodes)
        self.assertIn('Heunggongvirae', nodes)
        self.assertIn('Duplodnaviria', nodes)

        total_from_root = sum(link['value'] for link in links if nodes[link['source']] == 'All sequences')
        self.assertEqual(total_from_root, 15)

    def test_build_sankey_empty_taxonomy(self):
        """Test building Sankey data with empty taxonomy list"""
        taxonomy_list = []
        nodes, links = plot_taxonomy_sankey.build_sankey_data(taxonomy_list)

        self.assertEqual(len(nodes), 1)
        self.assertEqual(nodes[0], 'All sequences')
        self.assertEqual(len(links), 0)

    def test_build_sankey_duplicate_names_different_paths(self):
        """Test building Sankey data with same taxon name in different paths"""
        taxonomy_list = [
            (5, ['Viruses', 'GroupA', 'Family1']),
            (3, ['Viruses', 'GroupB', 'Family1'])
        ]
        nodes, links = plot_taxonomy_sankey.build_sankey_data(taxonomy_list)

        family1_count = sum(1 for node in nodes if 'Family1' in node)
        self.assertEqual(family1_count, 2)

    def test_build_sankey_counts_accumulate(self):
        """Test that counts accumulate correctly"""
        taxonomy_list = [
            (10, ['Viruses', 'Heunggongvirae', 'Uroviricota']),
            (5, ['Viruses', 'Heunggongvirae', 'Uroviricota'])
        ]
        nodes, links = plot_taxonomy_sankey.build_sankey_data(taxonomy_list)

        viruses_idx = nodes.index('Viruses')
        viruses_out = sum(link['value'] for link in links if link['source'] == viruses_idx)
        self.assertEqual(viruses_out, 15)


class TestReadTsvTaxonomy(unittest.TestCase):
    """Test read_tsv_taxonomy function"""

    def test_read_standard_tsv(self):
        """Test reading standard TSV format"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("viral_sequence_name\ttaxonomy\n")
            f.write("seq1\tViruses;Heunggongvirae\n")
            f.write("seq2\tViruses;Duplodnaviria\n")
            tsv_file = f.name

        try:
            result = plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file, 'taxonomy')
            self.assertEqual(len(result), 2)
            self.assertEqual(result[0][0], 1)
            self.assertIn('Viruses', result[0][1])
        finally:
            os.unlink(tsv_file)

    def test_read_krona_format(self):
        """Test reading Krona format"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("10\tViruses\tHeunggongvirae\n")
            f.write("5\tViruses\tDuplodnaviria\n")
            tsv_file = f.name

        try:
            result = plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file)
            self.assertEqual(len(result), 2)
            self.assertEqual(result[0][0], 10)
            self.assertEqual(result[1][0], 5)
        finally:
            os.unlink(tsv_file)

    def test_read_tsv_with_na(self):
        """Test reading TSV with NA values"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("viral_sequence_name\ttaxonomy\n")
            f.write("seq1\tViruses;Heunggongvirae\n")
            f.write("seq2\tNA\n")
            tsv_file = f.name

        try:
            result = plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file, 'taxonomy')
            self.assertEqual(len(result), 1)
        finally:
            os.unlink(tsv_file)

    def test_read_empty_tsv(self):
        """Test reading empty TSV file"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("")
            tsv_file = f.name

        try:
            with self.assertRaises(SystemExit):
                plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file)
        finally:
            os.unlink(tsv_file)

    def test_read_reps_only(self):
        """Only rows whose ID equals Cluster_rep are kept with reps_only"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("ID\tCluster_rep\tSource_lineage\n")
            f.write("s1\ts1\tBacteria;Bacillota\n")
            f.write("s2\ts1\tBacteria;Bacillota\n")
            f.write("s3\ts3\tBacteria;Pseudomonadota\n")
            tsv_file = f.name

        try:
            all_rows = plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file, 'Source_lineage')
            self.assertEqual(len(all_rows), 3)
            reps = plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file, 'Source_lineage', reps_only=True)
            self.assertEqual([t for _, t in reps], ['Bacteria;Bacillota', 'Bacteria;Pseudomonadota'])
        finally:
            os.unlink(tsv_file)

    def test_read_reps_only_missing_column(self):
        """reps_only fails when the representative column is absent"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("ID\tSource_lineage\n")
            f.write("s1\tBacteria\n")
            tsv_file = f.name

        try:
            with self.assertRaises(SystemExit):
                plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file, 'Source_lineage', reps_only=True)
        finally:
            os.unlink(tsv_file)

    def test_read_ignores_taxid_lineages(self):
        """Lineages written as taxids (untranslated CAT_pack lineages) are ignored"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("ID\tSource_lineage\n")
            f.write("s1\tBacteria;Bacillota\n")
            f.write("s2\t1;131567;2;1224*\n")
            f.write("s3\t2157\n")
            tsv_file = f.name

        try:
            result = plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file, 'Source_lineage')
            self.assertEqual(result, [(1, 'Bacteria;Bacillota')])
        finally:
            os.unlink(tsv_file)

    def test_is_taxid_lineage(self):
        self.assertTrue(plot_taxonomy_sankey.is_taxid_lineage("1;131567;2;1224*"))
        self.assertFalse(plot_taxonomy_sankey.is_taxid_lineage("Bacteria;1224"))
        self.assertFalse(plot_taxonomy_sankey.is_taxid_lineage(""))

    def test_read_krona_format_with_empty_taxonomy(self):
        """Test reading Krona format with empty taxonomy"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.tsv') as f:
            f.write("10\t\t\n")
            f.write("5\tViruses\tHeunggongvirae\n")
            tsv_file = f.name

        try:
            result = plot_taxonomy_sankey.read_tsv_taxonomy(tsv_file)
            self.assertEqual(len(result), 2)
            self.assertEqual(result[0][1], 'Unclassified')
        finally:
            os.unlink(tsv_file)


class TestReadGffTaxonomy(unittest.TestCase):
    """Test read_gff_taxonomy function"""

    def test_read_gff_taxonomy(self):
        """Test reading taxonomy from GFF file"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.gff') as f:
            f.write("##gff-version 3\n")
            f.write("seq1\tVIRify\tregion\t1\t1000\t.\t+\t.\tID=seq1;taxonomy=Viruses;Heunggongvirae\n")
            f.write("seq2\tVIRify\tregion\t1\t2000\t.\t+\t.\tID=seq2;taxonomy=Viruses;Duplodnaviria\n")
            gff_file = f.name

        try:
            result = plot_taxonomy_sankey.read_gff_taxonomy(gff_file)
            self.assertEqual(len(result), 2)
            self.assertEqual(result[0][0], 1)
        finally:
            os.unlink(gff_file)

    def test_read_gff_with_na_taxonomy(self):
        """Test reading GFF with NA taxonomy"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.gff') as f:
            f.write("##gff-version 3\n")
            f.write("seq1\tVIRify\tregion\t1\t1000\t.\t+\t.\tID=seq1;taxonomy=Viruses;Heunggongvirae\n")
            f.write("seq2\tVIRify\tregion\t1\t2000\t.\t+\t.\tID=seq2;taxonomy=NA\n")
            gff_file = f.name

        try:
            result = plot_taxonomy_sankey.read_gff_taxonomy(gff_file)
            self.assertEqual(len(result), 1)
        finally:
            os.unlink(gff_file)

    def test_read_gff_with_comments(self):
        """Test reading GFF with comment lines"""
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.gff') as f:
            f.write("##gff-version 3\n")
            f.write("# This is a comment\n")
            f.write("seq1\tVIRify\tregion\t1\t1000\t.\t+\t.\tID=seq1;taxonomy=Viruses\n")
            gff_file = f.name

        try:
            result = plot_taxonomy_sankey.read_gff_taxonomy(gff_file)
            self.assertEqual(len(result), 1)
        finally:
            os.unlink(gff_file)


class TestSankeyLinksTable(unittest.TestCase):
    """The table written with --output-table has the same links and counts as the plot."""

    LEVELS = ['realm', 'kingdom', 'phylum']

    def test_links_match_plot(self):
        data = [(3, ['Duplodnaviria', 'Heunggongvirae']), (2, ['Duplodnaviria', 'Other_k']), (1, ['Riboviria'])]
        rows = plot_taxonomy_sankey.sankey_links_table(data, self.LEVELS)
        nodes, links = plot_taxonomy_sankey.build_sankey_data(data)
        self.assertEqual(sorted(r['sequences'] for r in rows), sorted(l['value'] for l in links))
        self.assertEqual(rows[0], {
            'source_level': 'root', 'source': 'All sequences', 'target_level': 'realm',
            'target': 'Duplodnaviria', 'target_lineage': 'Duplodnaviria', 'sequences': 5,
        })
        kingdom = [r for r in rows if r['target_level'] == 'kingdom']
        self.assertEqual([r['target'] for r in kingdom], ['Heunggongvirae', 'Other_k'])
        self.assertEqual(kingdom[0]['target_lineage'], 'Duplodnaviria;Heunggongvirae')
        self.assertEqual(kingdom[0]['source'], 'Duplodnaviria')

    def test_other_node(self):
        data = plot_taxonomy_sankey.apply_top_hits([(3, ['A', 'x']), (1, ['B', 'y'])], 1)
        rows = plot_taxonomy_sankey.sankey_links_table(data, self.LEVELS)
        other = [r for r in rows if r['target'] == plot_taxonomy_sankey.OTHER_LABEL]
        self.assertEqual(len(other), 1)
        self.assertEqual(other[0]['sequences'], 1)
        self.assertEqual(other[0]['target_lineage'], plot_taxonomy_sankey.OTHER_LABEL)

    def test_write_table(self):
        rows = plot_taxonomy_sankey.sankey_links_table([(2, ['A'])], self.LEVELS)
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, 'x_sankey.tsv')
            plot_taxonomy_sankey.write_links_table(rows, out)
            with open(out) as f:
                lines = f.read().splitlines()
        self.assertEqual(lines[0], 'source_level\tsource\ttarget_level\ttarget\ttarget_lineage\tsequences')
        self.assertEqual(lines[1], 'root\tAll sequences\trealm\tA\tA\t2')



class TestKronaTable(unittest.TestCase):
    """The table written with --output-krona holds the plotted (reduced) paths."""

    def test_merges_paths_after_reduction(self):
        data = [(1, ['A', 'x', 'p']), (2, ['A', 'x', 'q']), (1, ['B', 'y'])]
        data = plot_taxonomy_sankey.truncate_to_stop_level(data, ['l1', 'l2', 'l3'], 'l2')
        data = plot_taxonomy_sankey.apply_top_hits(data, 1)
        rows = plot_taxonomy_sankey.krona_counts(data)
        self.assertEqual(rows, [(3, ['A', 'x']), (1, [plot_taxonomy_sankey.OTHER_LABEL])])

    def test_totals_match_sankey_root(self):
        data = plot_taxonomy_sankey.apply_top_hits([(3, ['A', 'x']), (2, ['A', 'z']), (1, ['B', 'y'])], 1)
        rows = plot_taxonomy_sankey.krona_counts(data)
        nodes, links = plot_taxonomy_sankey.build_sankey_data(data)
        root_total = sum(l['value'] for l in links if nodes[l['source']] == 'All sequences')
        self.assertEqual(sum(c for c, _ in rows), root_total)
        self.assertIn((2, ['A', plot_taxonomy_sankey.OTHER_LABEL]), rows)

    def test_write_krona_table_roundtrip(self):
        """The Krona table is read back by read_tsv_taxonomy as Krona format."""
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, 'x_counts.tsv')
            plot_taxonomy_sankey.write_krona_table([(3, ['A', 'x']), (1, ['Other'])], out)
            with open(out) as f:
                self.assertEqual(f.read(), '3\tA\tx\n1\tOther\n')
            self.assertEqual(plot_taxonomy_sankey.read_tsv_taxonomy(out), [(3, 'A;x'), (1, 'Other')])

    def test_cli_writes_krona(self):
        with tempfile.TemporaryDirectory() as tmp:
            inp = os.path.join(tmp, 'in.tsv')
            with open(inp, 'w') as f:
                f.write('ID\tCluster_rep\tSource_lineage\n'
                        'a\ta\td__Bacteria;p__Bacillota;c__Bacilli;o__X\n'
                        'b\ta\td__Bacteria;p__Bacillota;c__Bacilli;o__Y\n'
                        'c\tc\td__Bacteria;p__Bacillota;c__Clostridia;o__Z\n')
            krona = os.path.join(tmp, 'k_counts.tsv')
            argv = ['plot_taxonomy_sankey.py', '--input', inp, '--output', os.path.join(tmp, 'k_sankey.html'),
                    '--taxonomy-column', 'Source_lineage', '--stop-level', 'class', '--top-hits', '20',
                    '--reps-only', '--output-krona', krona,
                    '--levels', 'domain', 'phylum', 'class', 'order']
            try:
                import plotly  # noqa: F401
            except ImportError:
                self.skipTest('plotly not installed')
            old = sys.argv
            sys.argv = argv
            try:
                plot_taxonomy_sankey.main()
            finally:
                sys.argv = old
            with open(krona) as f:
                lines = sorted(f.read().splitlines())
        self.assertEqual(lines, ['1\td__Bacteria\tp__Bacillota\tc__Bacilli', '1\td__Bacteria\tp__Bacillota\tc__Clostridia'])


if __name__ == '__main__':
    unittest.main()
