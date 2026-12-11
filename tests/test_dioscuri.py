#!/usr/bin/env python3
"""
Dioscuri tests (unittest, no extra packages beyond pysam; matplotlib for the PDF test).

    python3 -m unittest discover -s tests -v

The fixture tests build synthetic data with tests/make_fixtures.py (needs samtools, bgzip, tabix).
The comparison with Walker 2.2.0 runs only when the PyVCF API ('vcf' module, e.g. PyVCF3) is importable.
"""

import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DIOSCURI = os.path.join(ROOT, 'dioscuri.py')
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import dioscuri  # noqa: E402
import make_fixtures  # noqa: E402

HAVE_MPL = importlib.util.find_spec('matplotlib') is not None
HAVE_PYVCF = importlib.util.find_spec('vcf') is not None
HAVE_TOOLS = all(shutil.which(t) for t in ('samtools', 'bgzip', 'tabix'))
TEST_OPTS = ['--bin-size', '5000', '--epsilon-stride', '1', '--epsilon-min-pairs', '20']


def read_txt(path):
    with open(path) as f:
        header = f.readline().rstrip('\n').split('\t')
        rows = [dict(zip(header, line.rstrip('\n').split('\t'))) for line in f]
    return {int(r['pos']): r for r in rows}


def read_vcf(path, sample='CELL'):
    """{pos: {format field: value}} plus the list of record positions."""
    out, positions = {}, []
    with open(path) as f:
        for line in f:
            if line.startswith('##'):
                continue
            fields = line.rstrip('\n').split('\t')
            if line.startswith('#'):
                col = fields.index(sample)
                continue
            pos = int(fields[1])
            positions.append(pos)
            out[pos] = dict(zip(fields[8].split(':'), fields[col].split(':')))
    return out, positions


def read_qc(path):
    with open(path) as f:
        f.readline()
        return {m: v for _, m, v in (line.rstrip('\n').split('\t') for line in f)}


def ds_of(fields, key='DS'):
    v = fields.get(key, '.')
    return None if v in ('.', '', None) else float(v)


class TestScoring(unittest.TestCase):
    def test_symmetric(self):
        # swapping the haplotype labels does not change the score
        for a, r, oa, orf in ((1, 0, 0, 3), (5, 0, 0, 5), (9, 2, 1, 7)):
            self.assertAlmostEqual(dioscuri.ds_haplotype(a, r, oa, orf, 0.01), dioscuri.ds_haplotype(oa, orf, a, r, 0.01))

    def test_scale(self):
        # 5 ALT fragments on the mutated haplotype, no REF there: DS ~15
        e = 1e-3
        p_fp = 0.5 ** 5 / ((1 - e) ** 5 + 0.5 ** 5)      # one orientation: the haplotype with the ALT fragments
        self.assertAlmostEqual(dioscuri.ds_haplotype(5, 0, 0, 0, e), -10 * math.log10(p_fp), places=6)
        self.assertAlmostEqual(dioscuri.ds_haplotype(5, 0, 0, 0, e), 15.16, places=2)
        self.assertGreater(dioscuri.ds_haplotype(30, 0, 0, 0, 0.01), dioscuri.ds_haplotype(10, 0, 0, 0, 0.01))
        self.assertLess(dioscuri.ds_haplotype(3, 3, 0, 6, 0.01), 1)

    def test_other_haplotype_carries_no_evidence(self):
        # REF fragments of the non-mutated haplotype hardly change the score (they cancel between the models);
        # the 2.x / symmetric model counted them as support: 2 ALT + 8 other-haplotype REF gave DS ~30
        for e in (0.001, 0.01):
            self.assertAlmostEqual(dioscuri.ds_haplotype(2, 0, 0, 0, e), dioscuri.ds_haplotype(2, 0, 0, 8, e), places=2)
        self.assertLess(dioscuri.ds_haplotype(2, 0, 0, 8, 0.01), 7)

    def test_epsilon_effect(self):
        # one REF fragment among 10 on the mutated haplotype is more plausible for a true variant at higher background
        self.assertGreater(dioscuri.ds_haplotype(9, 1, 0, 5, 0.05), dioscuri.ds_haplotype(9, 1, 0, 5, 0.001))

    def test_artefact_fraction(self):
        # a lower assumed artefact fraction makes ALT-only evidence more convincing
        self.assertGreater(dioscuri.ds_haplotype(4, 0, 0, 4, 0.01, phi=0.25), dioscuri.ds_haplotype(4, 0, 0, 4, 0.01))

    def test_orientation_monotonic(self):
        # only the haplotype with ALT fragments can be the mutated one: more ALT never lowers the score
        # (scoring "mutation on the other haplotype, all ALT fragments errors" lifted 1 ALT + 2 REF above 3 ALT + 2 REF)
        for e in (0.001, 0.0045, 0.0445):
            for r in (0, 1, 2, 3):
                ws = [dioscuri.ds_haplotype(a, r, 0, 0, e) for a in range(1, 31)]
                self.assertTrue(all(y >= x - 1e-9 for x, y in zip(ws, ws[1:])), (e, r))
        self.assertEqual(dioscuri.ds_haplotype(0, 3, 0, 5, 0.01), 0.0)
        self.assertLess(dioscuri.ds_haplotype(1, 2, 0, 0, 0.0445), 0.5)
        # ALT on both haplotypes: both orientations scored, still symmetric
        self.assertAlmostEqual(dioscuri.ds_haplotype(6, 0, 2, 4, 0.01), dioscuri.ds_haplotype(2, 4, 6, 0, 0.01))

    def test_noise_mixture_score(self):
        e, q = 0.004, 0.16
        for args in ((5, 0, 0, 3), (9, 1, 0, 4), (12, 3, 1, 9)):
            self.assertAlmostEqual(dioscuri.ds_haplotype(*args, e, 0.5, 0.0, q), dioscuri.ds_haplotype(*args, e))
        # a noisy locus makes REF fragments on the mutated haplotype more plausible for a true variant ...
        self.assertGreater(dioscuri.ds_haplotype(10, 2, 0, 0, e, 0.5, 0.3, q), dioscuri.ds_haplotype(10, 2, 0, 0, e))
        self.assertGreater(dioscuri.ds_haplotype(10, 2, 0, 0, e, 0.5, 0.3, q), dioscuri.ds_haplotype(10, 2, 0, 0, e, 0.5,
                                                                                                    0.05, q))
        # ... and clean evidence slightly less conclusive
        self.assertLess(dioscuri.ds_haplotype(10, 0, 0, 0, e, 0.5, 0.3, q), dioscuri.ds_haplotype(10, 0, 0, 0, e))
        # an artefact (half of the fragments REF) stays contradicted
        self.assertLess(dioscuri.ds_haplotype(6, 6, 0, 0, e, 0.5, 0.5, q), 1)
        # the other haplotype still carries no evidence
        self.assertAlmostEqual(dioscuri.ds_haplotype(4, 1, 0, 0, e, 0.5, 0.2, q),
                               dioscuri.ds_haplotype(4, 1, 0, 9, e, 0.5, 0.2, q), places=6)

    def test_noise_fit_recovers_parameters(self):
        import random
        rnd = random.Random(5)
        coef = (-4.5, 0.9, 2.5)
        eps, q = 0.004, 0.15
        agg = {}
        for _ in range(30000):
            n, d = rnd.randint(4, 40), rnd.randint(20, 450)
            x1, x2 = dioscuri.noise_features(n, d)
            w = 1 / (1 + math.exp(-(coef[0] + coef[1] * x1 + coef[2] * x2)))
            p = q if rnd.random() < w else eps
            k = sum(rnd.random() < p for _ in range(n))
            key = (n, k, d // 25 * 25 + 12)
            agg[key] = agg.get(key, 0) + 1
        cfg = {'epsilon_min': 1e-4, 'epsilon_max': 0.2}
        fit = dioscuri.fit_noise_mixture([k + (c,) for k, c in agg.items()], cfg)
        self.assertAlmostEqual(fit['eps'], eps, delta=0.0015)
        self.assertAlmostEqual(fit['q'], q, delta=0.02)
        nz = {'w_coef': fit['w_coef']}
        for n, d in ((8, 100), (30, 300)):
            x1, x2 = dioscuri.noise_features(n, d)
            true_w = 1 / (1 + math.exp(-(coef[0] + coef[1] * x1 + coef[2] * x2)))
            self.assertAlmostEqual(dioscuri.noise_w(nz, n, d), true_w, delta=0.04)

    def test_posterior_matches_ws(self):
        # with phi fixed at 0.5 and equal priors, the posterior is exactly the DS probability
        noise = {'eps': 0.004, 'q': 0.16}
        model = {'prior': 0.5, 'weights': [1.0], 'phis': (0.5,)}
        for counts, w in (((5, 0, 0, 3), 0.0), ((9, 1, 0, 4), 0.1), ((3, 3, 1, 9), 0.3), ((2, 4, 6, 0), 0.05)):
            ll = dioscuri.candidate_logliks([counts + (w,)], noise, (0.5,))
            p, ds_l = dioscuri.artefact_posterior(ll, model)
            ws = dioscuri.ds_haplotype(*counts, noise['eps'], 0.5, w, noise['q'])
            self.assertAlmostEqual(ds_l, ws, places=6)
            self.assertAlmostEqual(-10 * math.log10(p), ws, places=6)
        # no ALT fragment: no evidence
        self.assertIsNone(dioscuri.candidate_logliks([(0, 3, 0, 2, 0.0)], noise, (0.5,)))
        # two independent blocks multiply: posterior odds = product of the per-block likelihood ratios (prior 0.5)
        b1, b2 = (4, 0, 0, 2, 0.0), (3, 1, 0, 3, 0.0)
        o = []
        for blocks in ([b1], [b2], [b1, b2]):
            p, _ = dioscuri.artefact_posterior(dioscuri.candidate_logliks(blocks, noise, (0.5,)), model)
            o.append(p / (1 - p))
        self.assertAlmostEqual(o[2], o[0] * o[1], places=9)

    def test_artefact_model_recovers_parameters(self):
        import random
        rnd = random.Random(11)
        noise = {'eps': 0.004, 'q': None}
        phis = dioscuri.ARTEFACT_PHI_GRID
        true_w = {0.5: 0.6, 0.7: 0.4}
        data, truth = [], []
        for _ in range(3000):
            n = rnd.randint(2, 25)
            art = rnd.random() < 0.8
            if art:
                phi = 0.5 if rnd.random() < true_w[0.5] else 0.7
                p_alt = phi
            else:
                p_alt = 1 - noise['eps']
            a = sum(rnd.random() < p_alt for _ in range(n))
            if a == 0:
                continue
            data.append(dioscuri.candidate_logliks([(a, n - a, 0, rnd.randint(0, 12), 0.0)], noise, phis))
            truth.append(art)
        fit = dioscuri.fit_artefact_model(data, phis)
        self.assertTrue(fit['converged'])
        self.assertAlmostEqual(fit['prior'], sum(truth) / len(truth), delta=0.04)
        w = dict(zip(phis, fit['weights']))
        self.assertGreater(w[0.5] + w[0.4] + w[0.6], 0.45)
        self.assertGreater(w[0.7] + w[0.6] + w[0.8], 0.3)
        mean_phi = sum(p * x for p, x in zip(phis, fit['weights']))
        self.assertAlmostEqual(mean_phi, 0.5 * 0.6 + 0.7 * 0.4, delta=0.05)
        # calibration: mean posterior = share of artefacts, within bands as well
        model = dict(fit, phis=phis)
        post = [dioscuri.artefact_posterior(ll, model)[0] for ll in data]
        self.assertAlmostEqual(sum(post) / len(post), sum(truth) / len(truth), delta=0.03)
        low = [t for p, t in zip(post, truth) if p < 0.2]
        self.assertLess(sum(low) / len(low), 0.2)

    def test_context_priors(self):
        import random
        rnd = random.Random(5)
        noise = {'eps': 0.004, 'q': None}
        phis = dioscuri.ARTEFACT_PHI_GRID
        rate = {'CT_other': 0.7, 'CT_CpG': 0.15, 'other': 0.1}
        data, groups = [], []
        for g, pi in rate.items():
            for _ in range(900):
                n = rnd.randint(3, 20)
                p_alt = 0.5 if rnd.random() < pi else 1 - noise['eps']
                a = sum(rnd.random() < p_alt for _ in range(n))
                if a:
                    data.append(dioscuri.candidate_logliks([(a, n - a, 0, 5, 0.0)], noise, phis))
                    groups.append(g)
        single = dioscuri.fit_artefact_model(data, phis)
        fit = dioscuri.fit_artefact_model(data, phis, groups=groups, anchor=single['prior'])
        for g, pi in rate.items():
            self.assertAlmostEqual(fit['priors'][g], pi, delta=0.07)
        self.assertGreater(fit['loglik'], single['loglik'])
        # a tiny group stays near the cell's single prior; unlabelled candidates take it
        small = dioscuri.fit_artefact_model(data, phis, groups=['x'] * (len(data) - 2) + ['tiny', None],
                                            anchor=single['prior'])
        self.assertAlmostEqual(small['priors']['tiny'], single['prior'], delta=0.05)
        self.assertEqual(sorted(small['priors']), ['tiny', 'x'])
        self.assertEqual(dioscuri.prior_group('A[C>T]G'), 'CT_CpG')
        self.assertEqual(dioscuri.prior_group('G[C>T]A'), 'CT_other')
        self.assertEqual(dioscuri.prior_group('A[T>C]G'), 'other')
        self.assertIsNone(dioscuri.prior_group(None))

    def test_nnls_signature_share(self):
        a = dioscuri.normalise([1.0 if i % 3 == 0 else 0.1 for i in range(96)])
        b = dioscuri.normalise([1.0 if i % 3 == 1 else 0.1 for i in range(96)])
        c = dioscuri.normalise([1.0 if i % 3 == 2 else 0.1 for i in range(96)])
        mix = dioscuri.normalise([0.3 * x + 0.5 * y + 0.2 * z for x, y, z in zip(a, b, c)])
        share, fit = dioscuri.signature_fit_share(mix, a, [b, c])
        self.assertAlmostEqual(share, 0.3, places=3)
        self.assertAlmostEqual(fit, 1.0, places=6)
        # a profile that is pure "true" gets no artefact weight (non-negativity)
        self.assertAlmostEqual(dioscuri.signature_fit_share(b, a, [b, c])[0], 0.0, places=6)
        chk = {'artefact': ('A', a), 'true': [('B', b), ('A2', a)]}
        self.assertEqual([n for n, _ in dioscuri.signature_check_collinear(chk)], ['A2'])

    def _sim_rows(self, purity, n=2500, prior=0.6, seed=7):
        import random
        rnd = random.Random(seed)
        rows = []
        for _ in range(n):
            depth = rnd.randint(3, 25)
            if rnd.random() < prior:
                p_alt = (0.5 if rnd.random() < 0.7 else 0.65) * (1 - purity)
            else:
                p_alt = (1 - 0.004) * (1 - purity)
            a = sum(rnd.random() < p_alt for _ in range(depth))
            if a == 0:
                continue
            rows.append(('1', 0, {'kind': 'SNV', 'candidate': True, 'block_counts': [(a, depth - a, 0, rnd.randint(0, 10),
                                                                                       0.0)]}))
        return rows

    def test_purity_recovered(self):
        cfg = {'artefact_fraction': 0.5, 'artefact_model_min_candidates': 50, 'purity': None}
        noise = {'eps': 0.004, 'q': None}
        for c_true in (0.0, 0.08):
            m = dioscuri.estimate_artefact_model(cfg, self._sim_rows(c_true), noise)
            self.assertAlmostEqual(m['SNV']['purity'], c_true, delta=0.025, msg=c_true)
            self.assertAlmostEqual(m['SNV']['prior'], 0.6, delta=0.06)
        # a fixed purity is used as given
        m = dioscuri.estimate_artefact_model(dict(cfg, purity=0.05), self._sim_rows(0.0), noise)
        self.assertEqual(m['SNV']['purity'], 0.05)
        # purity explains REF on the mutated haplotype of true mutations: P_artefact drops for clean-looking 9 ALT + 1 REF
        ll0 = dioscuri.candidate_logliks([(9, 1, 0, 0, 0.0)], noise, (0.5,), 0.0)
        ll1 = dioscuri.candidate_logliks([(9, 1, 0, 0, 0.0)], noise, (0.5,), 0.08)
        single = {'prior': 0.5, 'weights': [1.0], 'phis': (0.5,)}
        self.assertLess(dioscuri.artefact_posterior(ll1, single)[0], dioscuri.artefact_posterior(ll0, single)[0])

    def test_fdr_threshold(self):
        self.assertIsNone(dioscuri.fdr_threshold([0.5, 0.6], 0.1))
        self.assertEqual(dioscuri.fdr_threshold([0.01, 0.02, 0.05, 0.3, 0.9], 0.1), 0.3)    # mean of 4 = 0.095
        self.assertEqual(dioscuri.fdr_threshold([0.0, 0.0, 0.0, 0.0], 0.1), 0.0)

    def test_ghet_qc_flags(self):
        cfg = {'epsilon_min_fragments': 4, 'ghet_qc_min_pairs': 3, 'ghet_qc_pair_discordance': 0.05,
               'ghet_qc_bad_share': 0.5}
        edges = [('X', 'a', 10, 3), ('X', 'b', 12, 4), ('X', 'c', 10, 0),      # X: 2 of 3 pairs discordant
                 ('Y', 'd', 10, 3), ('Y', 'e', 10, 0), ('Y', 'f', 10, 1),      # Y: 1 of 3 (1 minor is not enough)
                 ('Z', 'g', 10, 5), ('Z', 'h', 3, 3)]                          # Z: one judged pair only
        self.assertEqual(dioscuri.flag_ghets(edges, cfg), {'X'})

    def test_legacy_no_underflow(self):
        # Walker 2.2.0 returned 0 here (all three likelihoods underflow to 0.0)
        self.assertAlmostEqual(dioscuri.ws_legacy(0, 7400), 18890.2, places=0)
        self.assertAlmostEqual(dioscuri.ws_legacy(0, 0), 10 * math.log10(3), places=6)
        self.assertAlmostEqual(dioscuri.ws_legacy(666, 74), 6.0, places=1)

    def test_fit_recovers_true_rate(self):
        cs = list(range(2, 13))
        pw = [1e7] * len(cs)
        m = [p * (5e-6 * 0.5 ** (c - 2) + 1e-6) for c, p in zip(cs, pw)]
        T, K, p, _ = dioscuri.fit_error_plus_true(cs, m, pw)
        self.assertAlmostEqual(T / 1e-6, 1.0, places=2)
        self.assertAlmostEqual(p, 0.5, places=2)

    def test_fit_fixed_p(self):
        cs = list(range(2, 13))
        pw = [1e7] * len(cs)
        m = [p * (5e-6 * 0.5 ** (c - 2) + 1e-6) for c, p in zip(cs, pw)]
        T, K, p, _ = dioscuri.fit_error_plus_true(cs, m, pw, p_fixed=0.5)
        self.assertEqual(p, 0.5)
        self.assertAlmostEqual(T / 1e-6, 1.0, places=2)

    def test_rate_interval(self):
        r, lo, hi = dioscuri.rate_interval(10, 1e6)
        self.assertTrue(lo < r < hi)
        self.assertAlmostEqual(r, 10.5 / (1e6 + 1))

    def test_bins_cover_every_position_once(self):
        bins = dioscuri.make_bins(['1'], {'1': 12000}, 5000)
        self.assertEqual(bins[0], ('1', 1, 5000))
        self.assertEqual(bins[1], ('1', 5001, 10000))
        self.assertEqual(bins[-1][2], dioscuri.MAX_POS)


def _aligned(cigar, quals, start0=100, seq=None):
    """A mapped pysam read for ReadView tests (cigar string, per-base qualities)."""
    import pysam
    header = pysam.AlignmentHeader.from_dict({'SQ': [{'SN': '1', 'LN': 10000}]})
    a = pysam.AlignedSegment(header)
    a.query_name = 'r'
    a.reference_id = 0
    a.reference_start = start0
    a.mapping_quality = 60
    a.cigarstring = cigar
    a.query_sequence = seq or 'A' * len(quals)
    a.query_qualities = pysam.qualitystring_to_array(''.join(chr(q + 33) for q in quals))
    return a


class TestInputs(unittest.TestCase):
    """1.1.1: AD as a single number, the copy-number table, multi-allelic records, indel reads."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='dioscuri_inputs_')

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def records(self, lines, info='##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="c">'):
        import pysam
        path = os.path.join(self.tmp, 'v.vcf')
        with open(path, 'w') as f:
            f.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=10000>\n%s\n'
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
                    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tC\n' % info)
            for line in lines:
                f.write(line + '\n')
        return list(pysam.VariantFile(path))

    def test_allele_vaf(self):
        self.assertIsNone(dioscuri.allele_vaf(15))              # header Number=1, one value: was a TypeError
        self.assertIsNone(dioscuri.allele_vaf((15,)))
        self.assertIsNone(dioscuri.allele_vaf(None))
        self.assertIsNone(dioscuri.allele_vaf((None, 3)))
        self.assertIsNone(dioscuri.allele_vaf((0, 0)))
        self.assertAlmostEqual(dioscuri.allele_vaf((6, 6)), 0.5)
        self.assertAlmostEqual(dioscuri.allele_vaf((6, 2, 4), 2), 4 / 12)

    def test_het_alt_index(self):
        for gt, k in (((0, 1), 1), ((1, 0), 1), ((0, 2), 2), ((2, 0), 2), ((1, 2), None), ((0, 0), None),
                      ((1, 1), None), (None, None), ((0, None), None), ((1,), None)):
            self.assertEqual(dioscuri.het_alt_index(gt), k, gt)

    def test_variant_info_multiallelic(self):
        recs = self.records(['1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/1',
                             '1\t20\t.\tC\tA,T\t.\tPASS\tGNOMAD_COMMON=0,1\tGT\t0/2',
                             '1\t30\t.\tACG\tA,ACGG\t.\tPASS\t.\tGT\t0/2',
                             '1\t40\t.\tAC\tGC\t.\tPASS\t.\tGT\t0/1'])
        v = dioscuri.variant_info(recs[0])
        self.assertEqual((v['kind'], v['alt'], v['pos0']), ('SNV', 'G', 9))
        v = dioscuri.variant_info(recs[1], 2)
        self.assertEqual((v['kind'], v['ref'], v['alt']), ('SNV', 'C', 'T'))
        self.assertFalse(dioscuri.is_known(recs[1], 'GNOMAD_COMMON', 1))
        self.assertTrue(dioscuri.is_known(recs[1], 'GNOMAD_COMMON', 2))
        v = dioscuri.variant_info(recs[2], 1)
        self.assertEqual((v['kind'], v['indel_len'], v['pos0']), ('indel', -2, 29))
        v = dioscuri.variant_info(recs[2], 2)       # ACG > ACGG = C > CG one base on: insertion of G
        self.assertEqual((v['kind'], v['ref'], v['alt'], v['indel_len'], v['pos0']), ('indel', 'C', 'CG', 1, 30))
        v = dioscuri.variant_info(recs[3])          # biallelic records are taken as they are (as in 1.1.0)
        self.assertEqual(v['kind'], None)

    def test_cnv_table_line_ends(self):
        path = os.path.join(self.tmp, 'cnv.tsv')
        with open(path, 'w', newline='') as f:
            f.write('start\tend\tcopy_number\tsample\tchrom\r\n10\t20\t3\tCELL\tchr1\r\n\r\n'
                    '30\t40\t2\tCELL\tchr1\r\n50\t60\t1\tCELL\tchr2\r\n\n')
        cnv = dioscuri.load_cnv_table(path, ['CELL'])
        self.assertEqual(cnv, {'CELL': {'chr1': [(10, 20, 'CN3')], 'chr2': [(50, 60, 'CN1')]}})
        self.assertEqual(dioscuri.cnv_label(cnv, 'CELL', 'chr1', 15), 'CN3')
        with open(path, 'w') as f:
            f.write('sample\tchrom\tstart\tend\nCELL\t1\t10\n')
        with self.assertRaises(SystemExit) as e:
            dioscuri.load_cnv_table(path, ['CELL'])
        self.assertIn('no value for end', str(e.exception))

    def test_indel_after(self):
        # 10M2I10M: the insertion after reference position 109
        hi = [40] * 22
        rv = dioscuri.ReadView(_aligned('10M2I10M', hi))
        self.assertEqual(rv.indel_after(109, 20), (2, 40))
        self.assertEqual(rv.indel_after(105, 20), (0, 40))
        low = [40] * 10 + [40, 10] + [40] * 10      # one inserted base below min_bq: not observed
        self.assertIsNone(dioscuri.ReadView(_aligned('10M2I10M', low)).indel_after(109, 20))
        self.assertEqual(dioscuri.ReadView(_aligned('10M2I10M', low)).indel_after(109, 0), (2, 40))
        self.assertEqual(dioscuri.ReadView(_aligned('10M2D10M', [40] * 20)).indel_after(109, 20), (-2, 40))
        for cigar, n in (('10M1I1D10M', 21), ('10M1D1I10M', 21), ('10M2I3D10M', 22)):
            rv = dioscuri.ReadView(_aligned(cigar, [40] * n))
            self.assertEqual(rv.indel_after(109, 20), (dioscuri.INDEL_COMPLEX, 40), cigar)
            var = {'is_snv': False, 'pos0': 109, 'indel_len': 1}
            self.assertEqual(dioscuri.somatic_class(rv, var, 20), (dioscuri.S_OTHER, 40), cigar)


    def test_cnv_table_numbers(self):
        path = os.path.join(self.tmp, 'cnv.tsv')
        with open(path, 'w') as f:
            f.write('sample\tchrom\tstart\tend\tcopy_number\tloh\n'
                    'CELL\t1\t1e+05\t200000.0\t2.0\tno\n'          # copy-neutral, floats: ignored
                    'CELL\t1\t300000.0\t4e5\t3.0\tno\n'
                    'CELL\t1\t500000\t600000\t1.98\tno\n'
                    'CELL\t2\t10\t20\t2.0\tyes\n'
                    'CELL\t3\t10\t20\tNA\tno\n')
        cnv = dioscuri.load_cnv_table(path, ['CELL'])
        self.assertEqual(cnv, {'CELL': {'1': [(300000, 400000, 'CN3'), (500000, 600000, 'CN1.98')],
                                        '2': [(10, 20, 'LOH')]}})
        for row, msg in (('CELL\t1\t10.5\t20\t3\tno\n', 'start'), ('CELL\t1\t10\t20\tthree\tno\n', 'copy_number')):
            with open(path, 'w') as f:
                f.write('sample\tchrom\tstart\tend\tcopy_number\tloh\n' + row)
            with self.assertRaises(SystemExit) as e:
                dioscuri.load_cnv_table(path, ['CELL'])
            self.assertIn('line 2: %s' % msg, str(e.exception))

    def test_indel_class_without_artefact_model(self):
        """No artefact model (e.g. < 50 SNV candidates): indels get classes from the DS thresholds, as SNVs do."""
        cfg = {'artefact_fraction': 0.5, 'artefact_prior': 'context', 'max_fdr': 0.1, 'max_call_p': 0.5,
               'qc_ds_low': 1.0, 'qc_ds_high': 10.0}
        rows = [('1', i, {'kind': kind, 'DS': ds, 'candidate': True, 'block_counts': []})
                for i, (kind, ds) in enumerate((('SNV', 20.0), ('SNV', 5.0), ('indel', 20.0), ('indel', 5.0),
                                                ('indel', 0.5), ('indel', None)))]
        dioscuri.apply_artefact_model(rows, {}, {}, cfg)
        self.assertEqual([r['class'] for _, _, r in rows],
                         ['supported', 'intermediate', 'supported', 'intermediate', 'contradicted', None])

    def test_option_ranges(self):
        req = ['-g', 'g.vcf.gz', '-s', 's.vcf.gz', '-b', 'c.bam', '-o', 'out']
        for bad in (['--epsilon-min', '0'], ['--epsilon-min', '0.3', '--epsilon-max', '0.2'], ['--epsilon-max', '0.5'],
                    ['--epsilon-min-pairs', '0'], ['--burden-blocks', '0'], ['--burden-block-size', '0'],
                    ['--burden-min-c', '0'], ['--burden-min-c', '40', '--burden-max-c', '30']):
            with self.assertRaises(SystemExit, msg=bad), open(os.devnull, 'w') as null:
                stderr, sys.stderr = sys.stderr, null
                try:
                    dioscuri.parse_args(req + bad)
                finally:
                    sys.stderr = stderr
        dioscuri.parse_args(req + ['--epsilon-min', '0.001', '--epsilon-max', '0.001'])

    @unittest.skipUnless(HAVE_MPL, 'matplotlib not installed')
    def test_signature_pages(self):
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
        classes = list(dioscuri.PROFILE_CLASSES)
        ps = {'n': {c: 10 for c in classes},
              'signatures': [('SIG%d' % i, [1 / 96] * 96, {c: 0.5 for c in classes}, (0.1, 0.9)) for i in range(23)]}
        path = os.path.join(self.tmp, 'sig.pdf')
        with PdfPages(path) as pdf:
            dioscuri.qc_page_signatures(pdf, plt, {'signatures_path': 'sigs.tsv'}, 'CELL', ps)
            self.assertEqual(pdf.get_pagecount(), 3)        # 10 + 10 + 3


@unittest.skipUnless(HAVE_TOOLS, 'samtools/bgzip/tabix not found')
class TestFixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix='dioscuri_test_')
        cls.fx = os.path.join(cls.tmp, 'fixtures')
        make_fixtures.main(cls.fx)
        with open(os.path.join(cls.fx, 'expected.json')) as f:
            cls.exp = json.load(f)
        cls.runs = {}

    @classmethod
    def tearDownClass(cls):
        if not os.environ.get('WALKER_KEEP_TEST'):
            shutil.rmtree(cls.tmp)

    def run_dioscuri(self, name, *extra, formats=('vcf', 'bed', 'txt'), threads=2):
        if name in self.runs:
            return self.runs[name]
        out = os.path.join(self.tmp, name)
        os.makedirs(out, exist_ok=True)
        cmd = [sys.executable, DIOSCURI, '-g', os.path.join(self.fx, 'germline.vcf.gz'),
               '-s', os.path.join(self.fx, 'somatic.vcf.gz'), '-b', os.path.join(self.fx, 'cell.bam'),
               '-o', os.path.join(out, 'CELL'), '-t', str(threads)] + TEST_OPTS + list(extra)
        for f in formats:
            cmd += ['-f', f]
        p = subprocess.run(cmd, cwd=out, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        prefix = os.path.join(out, 'CELL')
        self.runs[name] = prefix
        return prefix

    def row(self, txt, name):
        return txt[self.exp[name]['pos']]

    def test_default_counts(self):
        txt = read_txt(self.run_dioscuri('default') + '.dioscuri.txt')
        for name, e in self.exp.items():
            if name in ('epsilon', 'profiles'):
                continue
            r = self.row(txt, name)
            for key in ('n_cis', 'n_trans', 'n_other', 'fragments', 'mate_only_fragments', 'same_read_fragments',
                        'ghets_linked', 'ghets_in_window'):
                if key in e:
                    self.assertEqual(int(r[key]), e[key], '%s %s' % (name, key))
            for key in ('haplotype_blocks', 'read_backed_blocks'):
                if key in e:
                    self.assertEqual(int(r[key]), e[key], '%s %s' % (name, key))
            for key in ('mut_hap_alt', 'mut_hap_ref', 'other_hap_ref'):
                if key in e:
                    self.assertEqual(int(r[key]), e[key], '%s %s' % (name, key))
            if 'composite_c' in e:
                want = 'NA' if e['composite_c'] is None else str(e['composite_c'])
                self.assertEqual(r['composite_c'], want, '%s composite_c' % name)
            if e.get('scored') is False:
                self.assertEqual(r['DS'], 'NA', name)

    def test_symmetry_on_reads(self):
        txt = read_txt(self.run_dioscuri('default') + '.dioscuri.txt')
        self.assertAlmostEqual(float(self.row(txt, 'S1')['DS']), float(self.row(txt, 'S2')['DS']), places=6)
        self.assertGreaterEqual(float(self.row(txt, 'S1')['DS']), 15)
        self.assertLess(float(self.row(txt, 'S3')['DS']), 1)

    def test_epsilon_estimate(self):
        qc = read_qc(self.run_dioscuri('default') + '.dioscuri.qc.tsv')
        e = self.exp['epsilon']
        # one discordant fragment in every 5th pair: no distinct noisy component, so the noise model falls back to one
        # epsilon (pairs after gHet QC; no gHet fails QC here) = the single pooled estimate
        self.assertEqual(qc['epsilon_single_status'], 'estimated')
        self.assertEqual(qc['noise_model'], 'single')
        self.assertEqual(int(qc['ghets_qc_flagged']), 0)
        self.assertAlmostEqual(float(qc['epsilon_single']), e['estimate'], places=5)
        self.assertEqual(int(qc['ghet_pairs_usable']), e['pairs_usable'])
        self.assertEqual(int(qc['ghet_pairs_one_haplotype']), e['pairs_one_haplotype'])
        self.assertEqual(int(qc['ghet_pairs_high_discordance']), e['pairs_high_discordance'])
        self.assertEqual(int(qc['ghet_minor_fragments']), e['minor_fragments'])
        self.assertEqual(int(qc['ghet_pair_fragments']), e['pair_fragments'])
        self.assertAlmostEqual(float(qc['epsilon']), e['estimate'], places=5)

    def test_every_record_once(self):
        prefix = self.run_dioscuri('default')
        _, positions = read_vcf(prefix + '.dioscuri.vcf')
        expected = sorted(int(line.split('\t')[1]) for line in subprocess.run(
            ['bgzip', '-dc', os.path.join(self.fx, 'somatic.vcf.gz')], capture_output=True, text=True,
            check=True).stdout.splitlines() if not line.startswith('#'))
        self.assertEqual(positions, expected)
        self.assertIn(45001, positions)
        self.assertIn(49998, positions)

    def test_vcf_matches_txt(self):
        prefix = self.run_dioscuri('default')
        vcf, _ = read_vcf(prefix + '.dioscuri.vcf')
        txt = read_txt(prefix + '.dioscuri.txt')
        for pos, r in txt.items():
            ws = ds_of(vcf[pos])
            if r['DS'] == 'NA':
                self.assertIsNone(ws)
            else:
                self.assertAlmostEqual(ws, float(r['DS']), delta=1e-3 * max(1, abs(ws)))

    def test_no_mate_linkage(self):
        txt = read_txt(self.run_dioscuri('nomate', '--no-mate-linkage') + '.dioscuri.txt')
        self.assertEqual(self.row(txt, 'S4')['DS'], 'NA')
        self.assertEqual(int(self.row(txt, 'S1')['n_cis']), 12)

    def test_mapq0(self):
        txt = read_txt(self.run_dioscuri('mapq0', '--min-mapq', '0') + '.dioscuri.txt')
        r = self.row(txt, 'S12')
        self.assertEqual(int(r['n_trans']), self.exp['S12']['mapq0_n_trans'])
        self.assertEqual(int(r['n_cis']), self.exp['S12']['mapq0_n_cis'])

    def test_threads_identical(self):
        a = self.run_dioscuri('default')
        b = self.run_dioscuri('single', threads=1)
        for ext in ('.dioscuri.txt', '.dioscuri.bed', '.dioscuri.qc.tsv'):
            with open(a + ext) as fa, open(b + ext) as fb:
                self.assertEqual(fa.read(), fb.read(), ext)
        def body(path):
            with open(path) as f:
                return [line for line in f if not line.startswith('##dioscuriCommand')]
        self.assertEqual(body(a + '.dioscuri.vcf'), body(b + '.dioscuri.vcf'))

    def test_fixed_epsilon(self):
        qc = read_qc(self.run_dioscuri('fixed', '--epsilon', '0.001') + '.dioscuri.qc.tsv')
        self.assertEqual(float(qc['epsilon']), 0.001)
        self.assertTrue(qc['epsilon_status'].startswith('fixed'))

    def test_profiles(self):
        prefix = self.run_dioscuri('profiles', '--reference', os.path.join(self.fx, 'ref.fa'),
                                 '--profile-min-variants', '1', '--signatures', os.path.join(self.fx, 'signatures.tsv'),
                                 '--signatures-exclude', 'SBSblood')
        qc = read_qc(prefix + '.dioscuri.qc.tsv')
        e = self.exp['profiles']
        for cls in ('supported', 'contradicted', 'unscored', 'all candidates'):
            self.assertEqual(int(qc['profile_n_' + cls.replace(' ', '_')]), e[cls], cls)
        self.assertEqual(int(qc['profile_snvs_non_candidate']), e['non_candidate'])
        self.assertEqual(int(qc['profile_snvs_mismatch']), 0)
        w = float(qc['profile_artefact_share_unscored'])
        self.assertTrue(0 <= w <= 1)
        # reference signatures: two compared, SBSblood excluded
        self.assertIn('signature_cosine_FLAT_contradicted', qc)
        self.assertIn('signature_cosine_CT_ONLY_supported', qc)
        self.assertFalse(any('SBSblood' in k for k in qc))
        self.assertTrue(0 <= float(qc['signature_artefact_share_unscored_FLAT']) <= 1)
        # context of S1 from the reference, pyrimidine convention
        txt = read_txt(prefix + '.dioscuri.txt')
        with open(os.path.join(self.fx, 'ref.fa')) as f:
            seq = ''.join(line.strip() for line in f if not line.startswith('>'))
        for name in ('S1', 'S3', 'S10'):
            r = self.row(txt, name)
            pos0 = int(r['pos']) - 1
            tri, ref, alt = seq[pos0 - 1:pos0 + 2], r['ref'], r['alt']
            if ref in 'AG':
                comp = str.maketrans('ACGT', 'TGCA')
                tri, ref, alt = tri.translate(comp)[::-1], ref.translate(comp), alt.translate(comp)
            self.assertEqual(r['context'], '%s[%s>%s]%s' % (tri[0], ref, alt, tri[2]), name)
        self.assertEqual(self.row(txt, 'S13')['candidate'], 'no')
        self.assertEqual(dioscuri.sbs96_context.__name__, 'sbs96_context')
        self.assertEqual(len(dioscuri.SBS96), 96)

    def test_burden(self):
        prefix = self.run_dioscuri('burden', '--burden', '--burden-blocks', '6', '--burden-block-size', '20000',
                                 '--burden-min-c', '3', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'))
        qc = read_qc(prefix + '.dioscuri.qc.tsv')
        self.assertEqual(int(qc['burden_blocks']), 6)
        self.assertEqual(int(qc['burden_autosomal_bp']), 130_000)
        self.assertGreater(float(qc['burden_powered_fraction']), 0)
        # discordance-free candidate SNVs with c >= 2: S1, S2, S4, S5, S6, S12, S14, S15
        self.assertEqual(int(qc['burden_variants_with_composite_c']), 8)
        self.assertGreater(float(qc['burden_snvs_pooled']), 0)
        self.assertEqual(qc['burden_snvs'], qc['burden_snvs_pooled'])     # headline = pooled rate
        self.assertIn('burden_free_p_warning', qc)
        with open(prefix + '.dioscuri.burden.txt') as f:
            rows = [line.split('\t') for line in f.read().splitlines()[1:]]
        self.assertEqual(sum(int(r[2]) for r in rows), 8)
        self.assertGreater(sum(int(r[3]) for r in rows), 0)
        # identical with one thread (deterministic block sampling)
        single = self.run_dioscuri('burden1', '--burden', '--burden-blocks', '6', '--burden-block-size', '20000',
                                 '--burden-min-c', '3', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'),
                                 threads=1)
        with open(prefix + '.dioscuri.burden.txt') as a, open(single + '.dioscuri.burden.txt') as b:
            self.assertEqual(a.read(), b.read())

    def test_power_map_exact(self):
        """Block around S1: 12 fragments (6 per haplotype), read 1 at 2445 + i covers the gHet at 0-based 2540."""
        cfg = {'cell_bams': {'CELL': [os.path.join(self.fx, 'cell.bam')]}, 'cells': ['CELL'], 'ghet_sample': None,
               'germline': os.path.join(self.fx, 'germline.vcf.gz'), 'somatic': os.path.join(self.fx, 'somatic.vcf.gz'),
               'phased_vcfs': [], 'reference': None, 'max_insert': 1000, 'min_bq': 20, 'min_mapq': 20,
               'include_improper_pairs': False, 'burden_max_c': 30}
        dioscuri.worker_init(cfg)
        start0, end0 = 2400, 2700
        hist = dioscuri.burden_block(('1', start0, end0))['CELL']
        want = {}
        for hap in (0, 1):
            starts = [2445 + i for i in range(12) if i % 2 == hap]
            for x in range(start0, end0):
                c = sum(1 for s1 in starts if s1 <= x < s1 + 100)
                if c and x != 2540:
                    want[c] = want.get(c, 0) + 1
        self.assertEqual(dict(hist), want)

    def test_known_variants(self):
        prefix = self.run_dioscuri('known', '--reference', os.path.join(self.fx, 'ref.fa'), '--profile-min-variants', '1',
                                 '--known-info', 'GNOMAD_COMMON')
        qc = read_qc(prefix + '.dioscuri.qc.tsv')
        self.assertEqual(int(qc['known_population_variants']), 1)
        # S10 (known) is no longer a candidate: one unscored SNV fewer in the profiles
        self.assertEqual(int(qc['profile_n_unscored']), self.exp['profiles']['unscored'] - 1)
        self.assertEqual(self.row(read_txt(prefix + '.dioscuri.txt'), 'S10')['candidate'], 'no')
        # without --known-info nothing changes
        qc0 = read_qc(self.run_dioscuri('profiles', '--reference', os.path.join(self.fx, 'ref.fa'),
                                      '--profile-min-variants', '1', '--signatures',
                                      os.path.join(self.fx, 'signatures.tsv'), '--signatures-exclude',
                                      'SBSblood') + '.dioscuri.qc.tsv')
        self.assertEqual(int(qc0['known_population_variants']), 0)

    def test_phased_vcf(self):
        prefix = self.run_dioscuri('phased', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'))
        qc = read_qc(prefix + '.dioscuri.qc.tsv')
        e = self.exp['epsilon']
        self.assertEqual(int(qc['ghet_phase_pairs_compared']), e['phase_pairs_compared'])
        self.assertAlmostEqual(float(qc['ghet_phase_agreement']), e['phase_agreement'], places=5)
        # the phased VCF changes DS only where it joins read-backed blocks (S15)
        a = read_txt(prefix + '.dioscuri.txt')
        b = read_txt(self.run_dioscuri('default') + '.dioscuri.txt')
        for pos in a:
            if pos != self.exp['S15']['pos']:
                self.assertEqual(a[pos]['DS'], b[pos]['DS'], pos)

    def eps(self, name):
        return float(read_qc(self.run_dioscuri(name) + '.dioscuri.qc.tsv')['epsilon'])

    def test_pooling_read_backed(self):
        txt = read_txt(self.run_dioscuri('default') + '.dioscuri.txt')
        e = self.eps('default')
        r = self.row(txt, 'S14')
        self.assertEqual(int(r['haplotype_blocks']), 1)
        self.assertEqual(int(r['read_backed_blocks']), 1)
        self.assertAlmostEqual(float(r['DS']), dioscuri.ds_haplotype(6, 0, 0, 6, e), places=3)
        self.assertAlmostEqual(float(r['DS_ghet_mean']), dioscuri.ds_haplotype(3, 0, 0, 3, e), places=3)
        self.assertGreater(float(r['DS']), float(r['DS_ghet_mean']))
        r = self.row(txt, 'S15')
        self.assertEqual(int(r['haplotype_blocks']), 2)
        self.assertAlmostEqual(float(r['DS']), dioscuri.ds_haplotype(2, 0, 0, 2, e), places=3)

    def test_pooling_joined_by_phase(self):
        prefix = self.run_dioscuri('phased', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'))
        r = self.row(read_txt(prefix + '.dioscuri.txt'), 'S15')
        e = self.eps('phased')
        self.assertEqual(int(r['haplotype_blocks']), 1)
        self.assertEqual(int(r['blocks_joined_by_phase']), 2)
        self.assertAlmostEqual(float(r['DS']), dioscuri.ds_haplotype(4, 0, 0, 4, e), places=3)

    def test_no_pooling(self):
        txt = read_txt(self.run_dioscuri('nopool', '--no-ghet-pooling') + '.dioscuri.txt')
        r = self.row(txt, 'S14')
        self.assertEqual(r['DS'], r['DS_ghet_mean'])

    def test_ghet_sample_normal(self):
        txt = read_txt(self.run_dioscuri('normal', '--ghet-sample', 'NORMAL') + '.dioscuri.txt')
        r = self.row(txt, 'S16')
        self.assertEqual(int(r['n_cis']), self.exp['S16']['normal_n_cis'])
        self.assertNotEqual(r['DS'], 'NA')

    def test_artefact_model_outputs(self):
        prefix = self.run_dioscuri('artefact', '--artefact-model-min-candidates', '3')
        txt = read_txt(prefix + '.dioscuri.txt')
        vcf, _ = read_vcf(prefix + '.dioscuri.vcf')
        qc = read_qc(prefix + '.dioscuri.qc.tsv')
        self.assertEqual(qc['artefact_model_SNV_status'], 'fitted')
        prior = float(qc['artefact_model_SNV_prior'])
        self.assertTrue(0 < prior < 1)
        n = 0
        for pos, r in txt.items():
            if r['block_counts'] == '.':
                self.assertEqual(r['P_artefact'], 'NA')
                continue
            n += 1
            p = float(r['P_artefact'])
            self.assertTrue(0 <= p <= 1)
            self.assertAlmostEqual(float(vcf[pos]['DSP']), p, delta=1e-4)
            # block counts reproduce the pooled counts and the DS (single block)
            blocks = [tuple(float(x) for x in b.split(',')) for b in r['block_counts'].split(';')]
            if len(blocks) == 1:
                a0, r0, a1, r1, w = blocks[0]
                self.assertEqual(int(a0 + r0 + a1 + r1), int(r['mut_hap_alt']) + int(r['mut_hap_ref'])
                                 + int(r['other_hap_alt']) + int(r['other_hap_ref']))
        self.assertGreater(n, 3)
        # clean evidence = low P_artefact; half the mutated haplotype REF = high P_artefact
        self.assertLess(float(self.row(txt, 'S1')['P_artefact']), float(self.row(txt, 'S3')['P_artefact']))
        # default minimum (50 candidates) not reached in the fixture: no fit, NA everywhere
        qc0 = read_qc(self.run_dioscuri('default') + '.dioscuri.qc.tsv')
        self.assertTrue(qc0['artefact_model_SNV_status'].startswith('too few candidates'))
        self.assertTrue(all(r['P_artefact'] == 'NA' for r in read_txt(self.run_dioscuri('default') + '.dioscuri.txt')
                            .values()))

    def test_artefact_prior_switch(self):
        ref = os.path.join(self.fx, 'ref.fa')
        opts = ('--artefact-model-min-candidates', '3')
        runs = {}
        for name, extra in (('ctx', ('--reference', ref)), ('one', ('--reference', ref, '--artefact-prior', 'single')),
                            ('noref', ())):
            prefix = self.run_dioscuri('prior_' + name, *(opts + extra))
            runs[name] = (read_txt(prefix + '.dioscuri.txt'), read_vcf(prefix + '.dioscuri.vcf')[0],
                          read_qc(prefix + '.dioscuri.qc.tsv'))
        self.assertEqual(runs['ctx'][2]['artefact_model_SNV_prior_used'], 'context')
        self.assertEqual(runs['one'][2]['artefact_model_SNV_prior_used'], 'single')
        self.assertEqual(runs['noref'][2]['artefact_model_SNV_prior_used'], 'single')
        for pos, r in runs['ctx'][0].items():
            o = runs['one'][0][pos]
            # both fits are written whatever the switch; the switch only picks DSP / DSC
            for k in ('P_artefact_single', 'class_single', 'P_artefact_context', 'class_context', 'DS'):
                self.assertEqual(r[k], o[k], (pos, k))
            self.assertEqual((r['P_artefact'], r['class']), (r['P_artefact_context'], r['class_context']))
            self.assertEqual((o['P_artefact'], o['class']), (o['P_artefact_single'], o['class_single']))
            self.assertEqual(runs['noref'][0][pos]['P_artefact_context'] == 'NA', r['type'] == 'SNV' or r['P_artefact_single'] == 'NA')
            if r['P_artefact_context'] != 'NA':
                self.assertEqual(runs['ctx'][1][pos]['DSCX'], r['class_context'])
                self.assertEqual(runs['ctx'][1][pos]['DSCS'], r['class_single'])

    def test_classes_and_cnv_table(self):
        exp = self.exp
        cnv = os.path.join(self.tmp, 'cnv.tsv')
        with open(cnv, 'w') as f:
            f.write('sample\tchrom\tstart\tend\tcopy_number\tloh\n')
            f.write('CELL\t%s\t%d\t%d\t3\tno\n' % (self.contig(), exp['S1']['pos'] - 10, exp['S1']['pos'] + 10))
            f.write('OTHER\t%s\t1\t100000000\t1\tyes\n' % self.contig())
        prefix = self.run_dioscuri('classes', '--artefact-model-min-candidates', '3', '--cnv-table', cnv)
        txt = read_txt(prefix + '.dioscuri.txt')
        vcf, _ = read_vcf(prefix + '.dioscuri.vcf')
        qc = read_qc(prefix + '.dioscuri.qc.tsv')
        for pos, r in txt.items():
            if r['DS'] == 'NA':
                self.assertEqual(r['class'], 'NA')
                continue
            self.assertIn(r['class'], ('supported', 'intermediate', 'contradicted'))
            self.assertEqual(r['class'] == 'contradicted', float(r['DS']) < 1, pos)
            self.assertEqual(vcf[pos].get('DSC'), r['class'])
        s1 = self.row(txt, 'S1')
        self.assertEqual(s1['cnv'], 'CN3')
        self.assertEqual(vcf[exp['S1']['pos']].get('DSR'), 'CN3')
        self.assertTrue(all(r['cnv'] == '.' for p, r in txt.items() if p != exp['S1']['pos']))
        self.assertEqual(int(qc['candidates_in_cnv_regions']), 1 if s1['candidate'] == 'yes' else 0)
        self.assertEqual(int(qc['cnv_regions']), 1)
        self.assertTrue(0 <= float(qc['purity_admixture']) <= 0.2)

    def test_multiallelic_scores_the_cells_allele(self):
        """Every candidate rewritten as ALT=decoy,alt with GT 0/2: the same scores as the biallelic records (1/2 cells:
        test_het_alt_index)."""
        import gzip
        src = os.path.join(self.fx, 'somatic.vcf.gz')
        out_dir = os.path.join(self.tmp, 'multi_in')
        os.makedirs(out_dir, exist_ok=True)
        path = os.path.join(out_dir, 'somatic.vcf')
        alts = {}
        with gzip.open(src, 'rt') as f, open(path, 'w') as o:
            for line in f:
                if line.startswith('#'):
                    o.write(line)
                    continue
                x = line.rstrip('\n').split('\t')
                ref, alt = x[3], x[4]
                alts[int(x[1])] = alt
                decoy = make_fixtures.other_base(ref[0], 2) + ref[1:]
                if decoy == alt:
                    decoy = make_fixtures.other_base(ref[0], 3) + ref[1:]
                x[4] = decoy + ',' + alt
                if x[7].startswith('GNOMAD_COMMON='):
                    x[7] = 'GNOMAD_COMMON=0,' + x[7].split('=')[1]
                gt_n, gt_c = x[9].split(':'), x[10].split(':')
                x[9] = '0/0:%s,0,%s' % (gt_n[1].split(',')[0], gt_n[1].split(',')[1])
                x[10] = '0/2:%s,0,%s' % (gt_c[1].split(',')[0], gt_c[1].split(',')[1])
                o.write('\t'.join(x) + '\n')
        subprocess.run(['bgzip', '-f', path], check=True)
        subprocess.run(['tabix', '-f', '-p', 'vcf', path + '.gz'], check=True)
        base = read_txt(self.run_dioscuri('default') + '.dioscuri.txt')
        prefix = os.path.join(self.tmp, 'multi', 'CELL')
        os.makedirs(os.path.dirname(prefix), exist_ok=True)
        cmd = [sys.executable, DIOSCURI, '-g', os.path.join(self.fx, 'germline.vcf.gz'), '-s', path + '.gz',
               '-b', os.path.join(self.fx, 'cell.bam'), '-o', prefix, '-t', '2', '-f', 'txt'] + TEST_OPTS
        p = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        multi = read_txt(prefix + '.dioscuri.txt')
        self.assertEqual(set(multi), set(base))
        for pos, r in base.items():
            m = multi[pos]
            self.assertEqual(m['alt'], alts[pos], pos)
            for k in r:
                if k != 'alt':
                    self.assertEqual(m[k], r[k], (pos, k))

    def test_signatures_without_reference_warns(self):
        out = os.path.join(self.tmp, 'sig_noref')
        os.makedirs(out, exist_ok=True)
        cmd = [sys.executable, DIOSCURI, '-g', os.path.join(self.fx, 'germline.vcf.gz'),
               '-s', os.path.join(self.fx, 'somatic.vcf.gz'), '-b', os.path.join(self.fx, 'cell.bam'),
               '-o', os.path.join(out, 'CELL'), '-f', 'txt', '--signatures',
               os.path.join(self.fx, 'signatures.tsv')] + TEST_OPTS
        p = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn('--signatures and --signature-check need --reference', p.stderr)

    def run_fail(self, name, *args):
        out = os.path.join(self.tmp, name)
        os.makedirs(out, exist_ok=True)
        cmd = [sys.executable, DIOSCURI, '-o', os.path.join(out, 'CELL'), '-f', 'txt'] + TEST_OPTS + list(args)
        p = subprocess.run(cmd, capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)
        return p.stderr

    def test_missing_index_stops(self):
        d = os.path.join(self.tmp, 'noindex')
        os.makedirs(d, exist_ok=True)
        bam = os.path.join(d, 'cell.bam')
        shutil.copy(os.path.join(self.fx, 'cell.bam'), bam)
        phased = os.path.join(d, 'phased.vcf.gz')
        shutil.copy(os.path.join(self.fx, 'phased.vcf.gz'), phased)
        g, s = os.path.join(self.fx, 'germline.vcf.gz'), os.path.join(self.fx, 'somatic.vcf.gz')
        err = self.run_fail('noindex_bam', '-g', g, '-s', s, '-b', bam)
        self.assertIn('no index', err)
        self.assertIn(bam, err)
        err = self.run_fail('noindex_phased', '-g', g, '-s', s, '-b', os.path.join(self.fx, 'cell.bam'),
                            '--phased-vcf', phased)
        self.assertIn('no index', err)
        self.assertIn(phased, err)

    def test_existing_output_fields_stop(self):
        import gzip
        path = os.path.join(self.tmp, 'with_ds.vcf')
        with gzip.open(os.path.join(self.fx, 'somatic.vcf.gz'), 'rt') as f, open(path, 'w') as o:
            for line in f:
                if line.startswith('#CHROM'):
                    o.write('##FORMAT=<ID=DSC,Number=1,Type=String,Description="old class">\n')
                o.write(line)
        subprocess.run(['bgzip', '-f', path], check=True)
        subprocess.run(['tabix', '-f', '-p', 'vcf', path + '.gz'], check=True)
        err = self.run_fail('with_ds', '-g', os.path.join(self.fx, 'germline.vcf.gz'), '-s', path + '.gz',
                            '-b', os.path.join(self.fx, 'cell.bam'))
        self.assertIn('already has FORMAT DSC', err)
        self.assertIn('bcftools annotate -x FORMAT/DSC', err)

    def test_output_fields_listed(self):
        """OUTPUT_FORMATS (checked on the input) = the FORMAT fields Dioscuri defines."""
        import pysam
        h = pysam.VariantHeader()
        dioscuri.add_header_lines(h, {'argv': [], 'cells': [], 'max_fdr': 0.1}, {})
        self.assertEqual(set(h.formats), set(dioscuri.OUTPUT_FORMATS))

    def contig(self):
        with open(os.path.join(self.fx, 'ref.fa')) as f:
            return f.readline()[1:].split()[0]

    @unittest.skipUnless(HAVE_MPL, 'matplotlib not installed')
    def test_pdf(self):
        prefix = self.run_dioscuri('pdf', '--reference', os.path.join(self.fx, 'ref.fa'), '--profile-min-variants', '1',
                                 '--signatures', os.path.join(self.fx, 'signatures.tsv'), '--signatures-exclude',
                                 'SBSblood', '--burden', '--burden-blocks', '6', '--burden-block-size', '20000',
                                 '--artefact-model-min-candidates', '3', '--signature-check', 'CT_ONLY,SBSblood,FLAT',
                                 formats=('vcf', 'pdf'))
        self.assertGreater(os.path.getsize(prefix + '.dioscuri.qc.pdf'), 10_000)

    @unittest.skipUnless(HAVE_PYVCF, "Walker 2.2.0 needs the PyVCF API ('vcf' module, e.g. PyVCF3)")
    def test_legacy_matches_2_2_0(self):
        """With all switches set to 2.x behaviour, Dioscuri reproduces Walker 2.2.0 where 2.2.0 had no bug."""
        prefix3 = self.run_dioscuri('legacy', '--legacy-scoring', '--no-mate-linkage', '--min-mapq', '0', '--min-bq',
                                  '0', '--include-improper-pairs', '--bin-size', '10000000')
        old = os.path.join(self.tmp, 'v2_2_0')
        os.makedirs(old, exist_ok=True)
        got = subprocess.run(['git', '-C', ROOT, 'show', 'v2.2.0:walker.py'], capture_output=True, text=True)
        if got.returncode != 0:
            self.skipTest('Walker 2.2.0 (git tag v2.2.0, walker.py) not in this repository')
        src = got.stdout
        # Harness changes only: unused imports removed (matplotlib/pandas/sklearn/numpy are not used by 2.2.0), fork start
        # method (2.2.0 passes open readers to its processes), dbNSFP header fix-up skipped and the WS header
        # entry given PyVCF3's extra type_code field (below)
        keep = []
        for line in src.splitlines():
            if line.startswith(('import matplotlib', 'matplotlib.use', 'import pandas', 'import numpy',
                                'from sklearn', 'from matplotlib')):
                continue
            keep.append(line)
        # PyVCF3's _Info has an extra field; the dbNSFP header fix-up is irrelevant for the fixtures
        keep = [l.replace('def fix_vcf_header( vcf_reader ):', 'def fix_vcf_header( vcf_reader ):\n    return vcf_reader')
                for l in keep]
        keep = [l.replace("pyvcf.parser._Format('WS',None,'Float','Walker score')",
                          "pyvcf.parser._Format('WS',None,'Float','Walker score',pyvcf.parser._encode_type('Float'))")
                for l in keep]
        script = '\n'.join(keep).replace('if __name__ == "__main__":\n',
                                         'if __name__ == "__main__":\n    mp.set_start_method("fork", force=True)\n')
        path = os.path.join(old, 'walker_2_2_0.py')
        with open(path, 'w') as f:
            f.write(script)
        p = subprocess.run([sys.executable, path, '-g', os.path.join(self.fx, 'germline.vcf.gz'),
                            '-s', os.path.join(self.fx, 'somatic.vcf.gz'), '-b', os.path.join(self.fx, 'cell.bam'),
                            '-o', 'CELL', '-t', '2', '-f', 'vcf'], cwd=old, capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        v2, _ = read_vcf(os.path.join(old, 'CELL.walker.vcf'))
        v3, _ = read_vcf(prefix3 + '.dioscuri.vcf')
        # S5 (overlapping mates), S6 (supplementary), S7/S8 (indel branches) differ by design
        for name in ('S1', 'S2', 'S3', 'S4', 'S10', 'S12'):
            pos = self.exp[name]['pos']
            a, b = ds_of(v2[pos], 'WS'), ds_of(v3[pos])
            if a is None or b is None:
                self.assertEqual(a, b, name)
            else:
                self.assertAlmostEqual(a, b, delta=1e-3 * max(1.0, abs(a)), msg=name)



class TestBatchReport(unittest.TestCase):
    """dioscuri_batch.py: flags from per-cell qc.tsv files, outliers, TSV outputs and the PDF."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='dioscuri_batch_')
        self.addCleanup(shutil.rmtree, self.tmp)
        base = {'dioscuri_version': '1.0.0', 'noise_model': 'mixture', 'epsilon_status': 'mixture (estimated)',
                'epsilon': '0.0035', 'noise_q': '0.15', 'ghet_phase_pairs_compared': '1000',
                'ghet_phase_agreement': '0.997', 'ghet_pairs_usable': '10000', 'ghets_qc_flagged': '100',
                'artefact_model_SNV_status': 'fitted', 'artefact_model_SNV_prior': '0.45',
                'artefact_model_SNV_mean_phi': '0.52', 'purity_admixture': '0', 'max_fdr': '0.1',
                'cnv_table': 'none', 'SNV_eligible': '4000', 'SNV_scored': '1200', 'SNV_scored_fraction': '0.3',
                'SNV_supported': '700', 'SNV_intermediate': '100', 'SNV_contradicted': '400',
                'profile_cosine_supported_contradicted': '0.4', 'burden_snvs': '3800',
                'all_fragments_median': '9'}
        cells = {'C%02d' % i: dict(base, SNV_supported=str(700 + 10 * i), burden_snvs=str(3800 + 20 * i),
                                   epsilon=str(0.0034 + 0.0001 * i)) for i in range(8)}
        cells['C01']['purity_admixture'] = '0.05'
        cells['C02']['artefact_model_SNV_status'] = 'too few candidates'
        cells['C03']['ghet_phase_agreement'] = '0.90'
        cells['C04']['epsilon'] = '0.02'                     # robust outlier
        cells['C05']['profile_cosine_supported_contradicted'] = '0.95'
        self.paths = []
        for c, m in cells.items():
            path = os.path.join(self.tmp, '%s.dioscuri.qc.tsv' % c)
            with open(path, 'w') as f:
                f.write('sample\tmetric\tvalue\n' + ''.join('%s\t%s\t%s\n' % (c, k, v) for k, v in m.items()))
            self.paths.append(path)
        self.meta = os.path.join(self.tmp, 'meta.csv')
        with open(self.meta, 'w', encoding='utf-8-sig') as f:
            f.write('Sample,Cell-type,Batch\n' + ''.join('%s,Blast,1\n' % c for c in cells))
        import dioscuri_batch
        self.mod = dioscuri_batch

    def read(self, prefix):
        with open(prefix + '.dioscuri.batch.tsv') as f:
            hdr = f.readline().rstrip('\n').split('\t')
            return {r[0]: dict(zip(hdr, r)) for r in (line.rstrip('\n').split('\t') for line in f)}

    def test_flags_and_tsv(self):
        prefix = os.path.join(self.tmp, 'b')
        self.assertEqual(self.mod.main(['-q'] + self.paths + ['--metadata', self.meta, '-o', prefix, '--no-pdf']), 0)
        rows = self.read(prefix)
        self.assertEqual(len(rows), 8)
        self.assertEqual(rows['C00']['flags'], 'none')
        self.assertIn('ADMIX', rows['C01']['flags'])
        self.assertIn('MODEL', rows['C02']['flags'])
        self.assertIn('PHASE', rows['C03']['flags'])
        self.assertIn('OUTLIER', rows['C04']['flags'])
        self.assertIn('epsilon high', rows['C04']['outliers'])
        self.assertIn('SUPART', rows['C05']['flags'])
        self.assertEqual(rows['C00']['group'], 'Blast')
        self.assertEqual(rows['C00']['batch'], '1')
        with open(prefix + '.dioscuri.batch.metrics.tsv') as f:
            self.assertEqual(sum(1 for _ in f) - 1, 8 * 24)

    def test_noise_and_model_flags(self):
        base = {'epsilon_status': 'single epsilon (120 pairs after gHet QC < 200)', 'noise_model': 'single',
                'artefact_model_SNV_status': 'not fitted'}
        for extra, noise, model in (({'noise_model_requested': 'mixture', 'artefact_model_enabled': 'yes'}, True, True),
                                    ({'noise_model_requested': 'single', 'artefact_model_enabled': 'no'}, False, False),
                                    ({}, False, True)):                          # qc.tsv before 1.1.2
            m = dict(base, **extra)
            f = self.mod.flags_for(m, self.mod.derive(m))
            self.assertEqual(('NOISE' in f, 'MODEL' in f), (noise, model), extra)

    def test_metadata_without_group_column(self):
        """Biological metrics are not outlier-tested across a batch without groups."""
        with open(self.paths[6]) as f:
            text = f.read().replace('\tSNV_supported\t760\n', '\tSNV_supported\t5000\n')
        with open(self.paths[6], 'w') as f:
            f.write(text)
        meta = os.path.join(self.tmp, 'nogroup.csv')
        with open(meta, 'w') as f:
            f.write('Sample,Batch\n' + ''.join('C%02d,1\n' % i for i in range(8)))
        prefix = os.path.join(self.tmp, 'ng')
        self.mod.main(['-q'] + self.paths + ['--metadata', meta, '-o', prefix, '--no-pdf'])
        self.assertNotIn('supported SNVs', self.read(prefix)['C06']['outliers'])
        prefix = os.path.join(self.tmp, 'g')
        self.mod.main(['-q'] + self.paths + ['--metadata', self.meta, '-o', prefix, '--no-pdf'])
        self.assertIn('supported SNVs', self.read(prefix)['C06']['outliers'])      # with groups: tested
        with self.assertRaises(SystemExit):
            self.mod.main(['-q'] + self.paths + ['--metadata', meta, '--group-column', 'Tissue', '-o', prefix,
                           '--no-pdf'])

    def test_dir_and_no_metadata(self):
        prefix = os.path.join(self.tmp, 'd')
        self.mod.main(['--dir', self.tmp, '-o', prefix, '--no-pdf'])
        rows = self.read(prefix)
        self.assertEqual(len(rows), 8)
        self.assertEqual({r['group'] for r in rows.values()}, {'all'})
        self.assertIn('epsilon high', rows['C04']['outliers'])          # technical: checked without groups

    def test_biological_outliers_need_groups(self):
        # one cell with many more supported SNVs (e.g. a blast among B cells): an outlier only within a known group
        path = self.paths[6]
        with open(path) as f:
            text = f.read().replace('SNV_supported\t760', 'SNV_supported\t5000')
        with open(path, 'w') as f:
            f.write(text)
        p1, p2 = os.path.join(self.tmp, 'nog'), os.path.join(self.tmp, 'g')
        self.mod.main(['-q'] + self.paths + ['-o', p1, '--no-pdf'])
        self.mod.main(['-q'] + self.paths + ['--metadata', self.meta, '-o', p2, '--no-pdf'])
        self.assertNotIn('supported SNVs', self.read(p1)['C06']['outliers'])
        self.assertIn('supported SNVs high', self.read(p2)['C06']['outliers'])

    def test_duplicate_sample_last_file_wins(self):
        # the same cell in two qc.tsv files (a re-run, when combining runs): the later file, not a merge of both
        rerun = os.path.join(self.tmp, 'rerun.dioscuri.qc.tsv')
        with open(rerun, 'w') as f:
            f.write('sample\tmetric\tvalue\nC00\tepsilon\t0.005\n')
        cells = self.mod.read_qc(self.paths + [rerun])
        self.assertEqual(len(cells), 8)
        self.assertEqual(cells['C00'], {'epsilon': '0.005'})

    @unittest.skipUnless(HAVE_MPL, 'matplotlib not available')
    def test_pdf(self):
        prefix = os.path.join(self.tmp, 'p')
        self.mod.main(['-q'] + self.paths + ['--metadata', self.meta, '-o', prefix])
        self.assertGreater(os.path.getsize(prefix + '.dioscuri.batch.pdf'), 10000)


if __name__ == '__main__':
    unittest.main()
