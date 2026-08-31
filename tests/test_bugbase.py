import unittest
import tempfile
import os
import numpy as np
import pandas as pd
import biom
from q2_bugbase._bugbase import predict_phenotypes
from q2_bugbase._visualizer import summarize_phenotypes

class TestBugBase(unittest.TestCase):

    def setUp(self):
        # Mock BIOM Feature Table (3 ASVs x 2 samples)
        matrix = np.array([
            [100, 200],  # ASV1: Escherichia coli
            [500, 600],  # ASV2: Streptococcus mutans
            [50, 80]     # ASV3: Pseudomonas aeruginosa
        ])
        self.table = biom.Table(
            matrix,
            observation_ids=['ASV1', 'ASV2', 'ASV3'],
            sample_ids=['Sample1', 'Sample2']
        )

        # Mock Taxonomy DataFrame
        self.taxonomy = pd.DataFrame({
            'Taxon': [
                'd__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Enterobacterales; f__Enterobacteriaceae; g__Escherichia; s__Escherichia_coli',
                'd__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; f__Streptococcaceae; g__Streptococcus; s__Streptococcus_mutans',
                'd__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Pseudomonadales; f__Pseudomonadaceae; g__Pseudomonas; s__Pseudomonas_aeruginosa'
            ],
            'Confidence': [0.99, 0.95, 0.98]
        }, index=['ASV1', 'ASV2', 'ASV3'])

    def test_predict_phenotypes_default(self):
        pheno_table = predict_phenotypes(self.table, self.taxonomy)
        self.assertIsInstance(pheno_table, biom.Table)
        self.assertEqual(len(pheno_table.ids(axis='sample')), 2)
        self.assertTrue(len(pheno_table.ids(axis='observation')) > 0)

    def test_predict_phenotypes_options(self):
        pheno_table = predict_phenotypes(
            self.table,
            self.taxonomy,
            normalize=False,
            copy_number_normalize=False,
            min_abundance=10.0
        )
        self.assertIsInstance(pheno_table, biom.Table)
        self.assertEqual(len(pheno_table.ids(axis='sample')), 2)

    def test_predict_phenotypes_duplicated_taxonomy_index(self):
        # Create taxonomy with duplicated ASV1 index
        dup_taxonomy = pd.DataFrame({
            'Taxon': [
                'd__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Enterobacterales; f__Enterobacteriaceae; g__Escherichia',
                'd__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Enterobacterales; f__Enterobacteriaceae; g__Escherichia',
                'd__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; f__Streptococcaceae; g__Streptococcus',
                'd__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Pseudomonadales; f__Pseudomonadaceae; g__Pseudomonas'
            ],
            'Confidence': [0.99, 0.99, 0.95, 0.98]
        }, index=['ASV1', 'ASV1', 'ASV2', 'ASV3'])

        pheno_table = predict_phenotypes(self.table, dup_taxonomy)
        self.assertIsInstance(pheno_table, biom.Table)

    def test_predict_phenotypes_empty_table(self):
        empty_table = biom.Table(np.zeros((0, 0)), observation_ids=[], sample_ids=[])
        with self.assertRaises(ValueError):
            predict_phenotypes(empty_table, self.taxonomy)

    def test_predict_phenotypes_no_common_features(self):
        mismatch_taxonomy = self.taxonomy.copy()
        mismatch_taxonomy.index = ['X1', 'X2', 'X3']
        with self.assertRaises(ValueError):
            predict_phenotypes(self.table, mismatch_taxonomy)

    def test_summarize_phenotypes_visualizer(self):
        pheno_table = predict_phenotypes(self.table, self.taxonomy)
        with tempfile.TemporaryDirectory() as tmpdir:
            summarize_phenotypes(tmpdir, pheno_table)
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'index.html')))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, 'bugbase_phenotype_table.tsv')))

if __name__ == '__main__':
    unittest.main()

