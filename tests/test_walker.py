#!/usr/bin/env python3
"""
Walker tests (unittest, no extra packages beyond pysam; matplotlib for the PDF test).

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
WALKER = os.path.join(ROOT, 'walker.py')
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import walker  # noqa: E402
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


def ws_of(fields):
    v = fields.get('WS', '.')
    return None if v in ('.', '', None) else float(v)


class TestScoring(unittest.TestCase):
    def test_symmetric(self):
        # swapping the haplotype labels does not change the score
        for a, r, oa, orf in ((1, 0, 0, 3), (5, 0, 0, 5), (9, 2, 1, 7)):
            self.assertAlmostEqual(walker.ws_haplotype(a, r, oa, orf, 0.01), walker.ws_haplotype(oa, orf, a, r, 0.01))

    def test_scale(self):
        # 5 ALT fragments on the mutated haplotype, no REF there: WS ~15
        e = 1e-3
        p_fp = (0.5 ** 5 + e ** 5) / ((1 - e) ** 5 + 0.5 ** 5 + 2 * e ** 5)
        self.assertAlmostEqual(walker.ws_haplotype(5, 0, 0, 0, e), -10 * math.log10(p_fp), places=6)
        self.assertAlmostEqual(walker.ws_haplotype(5, 0, 0, 0, e), 15.16, places=2)
        self.assertGreater(walker.ws_haplotype(30, 0, 0, 0, 0.01), walker.ws_haplotype(10, 0, 0, 0, 0.01))
        self.assertLess(walker.ws_haplotype(3, 3, 0, 6, 0.01), 1)

    def test_other_haplotype_carries_no_evidence(self):
        # REF fragments of the non-mutated haplotype hardly change the score (they cancel between the models);
        # the 2.x / symmetric model counted them as support: 2 ALT + 8 other-haplotype REF gave WS ~30
        for e in (0.001, 0.01):
            self.assertAlmostEqual(walker.ws_haplotype(2, 0, 0, 0, e), walker.ws_haplotype(2, 0, 0, 8, e), places=2)
        self.assertLess(walker.ws_haplotype(2, 0, 0, 8, 0.01), 7)

    def test_epsilon_effect(self):
        # one REF fragment among 10 on the mutated haplotype is more plausible for a true variant at higher background
        self.assertGreater(walker.ws_haplotype(9, 1, 0, 5, 0.05), walker.ws_haplotype(9, 1, 0, 5, 0.001))

    def test_artefact_fraction(self):
        # a lower assumed artefact fraction makes ALT-only evidence more convincing
        self.assertGreater(walker.ws_haplotype(4, 0, 0, 4, 0.01, phi=0.25), walker.ws_haplotype(4, 0, 0, 4, 0.01))

    def test_legacy_no_underflow(self):
        # Walker 2.2.0 returned 0 here (all three likelihoods underflow to 0.0)
        self.assertAlmostEqual(walker.ws_legacy(0, 7400), 18890.2, places=0)
        self.assertAlmostEqual(walker.ws_legacy(0, 0), 10 * math.log10(3), places=6)
        self.assertAlmostEqual(walker.ws_legacy(666, 74), 6.0, places=1)

    def test_fit_recovers_true_rate(self):
        cs = list(range(2, 13))
        pw = [1e7] * len(cs)
        m = [p * (5e-6 * 0.5 ** (c - 2) + 1e-6) for c, p in zip(cs, pw)]
        T, K, p, _ = walker.fit_error_plus_true(cs, m, pw)
        self.assertAlmostEqual(T / 1e-6, 1.0, places=2)
        self.assertAlmostEqual(p, 0.5, places=2)

    def test_fit_fixed_p(self):
        cs = list(range(2, 13))
        pw = [1e7] * len(cs)
        m = [p * (5e-6 * 0.5 ** (c - 2) + 1e-6) for c, p in zip(cs, pw)]
        T, K, p, _ = walker.fit_error_plus_true(cs, m, pw, p_fixed=0.5)
        self.assertEqual(p, 0.5)
        self.assertAlmostEqual(T / 1e-6, 1.0, places=2)

    def test_rate_interval(self):
        r, lo, hi = walker.rate_interval(10, 1e6)
        self.assertTrue(lo < r < hi)
        self.assertAlmostEqual(r, 10.5 / (1e6 + 1))

    def test_bins_cover_every_position_once(self):
        bins = walker.make_bins(['1'], {'1': 12000}, 5000)
        self.assertEqual(bins[0], ('1', 1, 5000))
        self.assertEqual(bins[1], ('1', 5001, 10000))
        self.assertEqual(bins[-1][2], walker.MAX_POS)


@unittest.skipUnless(HAVE_TOOLS, 'samtools/bgzip/tabix not found')
class TestFixtures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix='walker_test_')
        cls.fx = os.path.join(cls.tmp, 'fixtures')
        make_fixtures.main(cls.fx)
        with open(os.path.join(cls.fx, 'expected.json')) as f:
            cls.exp = json.load(f)
        cls.runs = {}

    @classmethod
    def tearDownClass(cls):
        if not os.environ.get('WALKER_KEEP_TEST'):
            shutil.rmtree(cls.tmp)

    def run_walker(self, name, *extra, formats=('vcf', 'bed', 'txt'), threads=2):
        if name in self.runs:
            return self.runs[name]
        out = os.path.join(self.tmp, name)
        os.makedirs(out, exist_ok=True)
        cmd = [sys.executable, WALKER, '-g', os.path.join(self.fx, 'germline.vcf.gz'),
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
        txt = read_txt(self.run_walker('default') + '.walker.txt')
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
                self.assertEqual(r['WS'], 'NA', name)

    def test_symmetry_on_reads(self):
        txt = read_txt(self.run_walker('default') + '.walker.txt')
        self.assertAlmostEqual(float(self.row(txt, 'S1')['WS']), float(self.row(txt, 'S2')['WS']), places=6)
        self.assertGreaterEqual(float(self.row(txt, 'S1')['WS']), 15)
        self.assertLess(float(self.row(txt, 'S3')['WS']), 1)

    def test_epsilon_estimate(self):
        qc = read_qc(self.run_walker('default') + '.walker.qc.tsv')
        e = self.exp['epsilon']
        self.assertEqual(qc['epsilon_status'], 'estimated')
        self.assertEqual(int(qc['ghet_pairs_usable']), e['pairs_usable'])
        self.assertEqual(int(qc['ghet_pairs_one_haplotype']), e['pairs_one_haplotype'])
        self.assertEqual(int(qc['ghet_pairs_high_discordance']), e['pairs_high_discordance'])
        self.assertEqual(int(qc['ghet_minor_fragments']), e['minor_fragments'])
        self.assertEqual(int(qc['ghet_pair_fragments']), e['pair_fragments'])
        self.assertAlmostEqual(float(qc['epsilon']), e['estimate'], places=5)

    def test_every_record_once(self):
        prefix = self.run_walker('default')
        _, positions = read_vcf(prefix + '.walker.vcf')
        expected = sorted(int(line.split('\t')[1]) for line in subprocess.run(
            ['bgzip', '-dc', os.path.join(self.fx, 'somatic.vcf.gz')], capture_output=True, text=True,
            check=True).stdout.splitlines() if not line.startswith('#'))
        self.assertEqual(positions, expected)
        self.assertIn(45001, positions)
        self.assertIn(49998, positions)

    def test_vcf_matches_txt(self):
        prefix = self.run_walker('default')
        vcf, _ = read_vcf(prefix + '.walker.vcf')
        txt = read_txt(prefix + '.walker.txt')
        for pos, r in txt.items():
            ws = ws_of(vcf[pos])
            if r['WS'] == 'NA':
                self.assertIsNone(ws)
            else:
                self.assertAlmostEqual(ws, float(r['WS']), delta=1e-3 * max(1, abs(ws)))

    def test_no_mate_linkage(self):
        txt = read_txt(self.run_walker('nomate', '--no-mate-linkage') + '.walker.txt')
        self.assertEqual(self.row(txt, 'S4')['WS'], 'NA')
        self.assertEqual(int(self.row(txt, 'S1')['n_cis']), 12)

    def test_mapq0(self):
        txt = read_txt(self.run_walker('mapq0', '--min-mapq', '0') + '.walker.txt')
        r = self.row(txt, 'S12')
        self.assertEqual(int(r['n_trans']), self.exp['S12']['mapq0_n_trans'])
        self.assertEqual(int(r['n_cis']), self.exp['S12']['mapq0_n_cis'])

    def test_threads_identical(self):
        a = self.run_walker('default')
        b = self.run_walker('single', threads=1)
        for ext in ('.walker.txt', '.walker.bed', '.walker.qc.tsv'):
            with open(a + ext) as fa, open(b + ext) as fb:
                self.assertEqual(fa.read(), fb.read(), ext)
        def body(path):
            with open(path) as f:
                return [line for line in f if not line.startswith('##walkerCommand')]
        self.assertEqual(body(a + '.walker.vcf'), body(b + '.walker.vcf'))

    def test_fixed_epsilon(self):
        qc = read_qc(self.run_walker('fixed', '--epsilon', '0.001') + '.walker.qc.tsv')
        self.assertEqual(float(qc['epsilon']), 0.001)
        self.assertTrue(qc['epsilon_status'].startswith('fixed'))

    def test_profiles(self):
        prefix = self.run_walker('profiles', '--reference', os.path.join(self.fx, 'ref.fa'),
                                 '--profile-min-variants', '1', '--signatures', os.path.join(self.fx, 'signatures.tsv'),
                                 '--signatures-exclude', 'SBSblood')
        qc = read_qc(prefix + '.walker.qc.tsv')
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
        txt = read_txt(prefix + '.walker.txt')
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
        self.assertEqual(walker.sbs96_context.__name__, 'sbs96_context')
        self.assertEqual(len(walker.SBS96), 96)

    def test_burden(self):
        prefix = self.run_walker('burden', '--burden', '--burden-blocks', '6', '--burden-block-size', '20000',
                                 '--burden-min-c', '3', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'))
        qc = read_qc(prefix + '.walker.qc.tsv')
        self.assertEqual(int(qc['burden_blocks']), 6)
        self.assertEqual(int(qc['burden_autosomal_bp']), 130_000)
        self.assertGreater(float(qc['burden_powered_fraction']), 0)
        # discordance-free candidate SNVs with c >= 2: S1, S2, S4, S5, S6, S12, S14, S15
        self.assertEqual(int(qc['burden_variants_with_composite_c']), 8)
        self.assertGreater(float(qc['burden_snvs_pooled']), 0)
        with open(prefix + '.walker.burden.txt') as f:
            rows = [line.split('\t') for line in f.read().splitlines()[1:]]
        self.assertEqual(sum(int(r[2]) for r in rows), 8)
        self.assertGreater(sum(int(r[3]) for r in rows), 0)
        # identical with one thread (deterministic block sampling)
        single = self.run_walker('burden1', '--burden', '--burden-blocks', '6', '--burden-block-size', '20000',
                                 '--burden-min-c', '3', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'),
                                 threads=1)
        with open(prefix + '.walker.burden.txt') as a, open(single + '.walker.burden.txt') as b:
            self.assertEqual(a.read(), b.read())

    def test_power_map_exact(self):
        """Block around S1: 12 fragments (6 per haplotype), read 1 at 2445 + i covers the gHet at 0-based 2540."""
        cfg = {'cell_bams': {'CELL': [os.path.join(self.fx, 'cell.bam')]}, 'cells': ['CELL'], 'ghet_sample': None,
               'germline': os.path.join(self.fx, 'germline.vcf.gz'), 'somatic': os.path.join(self.fx, 'somatic.vcf.gz'),
               'phased_vcfs': [], 'reference': None, 'max_insert': 1000, 'min_bq': 20, 'min_mapq': 20,
               'include_improper_pairs': False, 'burden_max_c': 30}
        walker.worker_init(cfg)
        start0, end0 = 2400, 2700
        hist = walker.burden_block(('1', start0, end0))['CELL']
        want = {}
        for hap in (0, 1):
            starts = [2445 + i for i in range(12) if i % 2 == hap]
            for x in range(start0, end0):
                c = sum(1 for s1 in starts if s1 <= x < s1 + 100)
                if c and x != 2540:
                    want[c] = want.get(c, 0) + 1
        self.assertEqual(dict(hist), want)

    def test_known_variants(self):
        prefix = self.run_walker('known', '--reference', os.path.join(self.fx, 'ref.fa'), '--profile-min-variants', '1',
                                 '--known-info', 'GNOMAD_COMMON')
        qc = read_qc(prefix + '.walker.qc.tsv')
        self.assertEqual(int(qc['known_population_variants']), 1)
        # S10 (known) is no longer a candidate: one unscored SNV fewer in the profiles
        self.assertEqual(int(qc['profile_n_unscored']), self.exp['profiles']['unscored'] - 1)
        self.assertEqual(self.row(read_txt(prefix + '.walker.txt'), 'S10')['candidate'], 'no')
        # without --known-info nothing changes
        qc0 = read_qc(self.run_walker('profiles', '--reference', os.path.join(self.fx, 'ref.fa'),
                                      '--profile-min-variants', '1', '--signatures',
                                      os.path.join(self.fx, 'signatures.tsv'), '--signatures-exclude',
                                      'SBSblood') + '.walker.qc.tsv')
        self.assertEqual(int(qc0['known_population_variants']), 0)

    def test_phased_vcf(self):
        prefix = self.run_walker('phased', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'))
        qc = read_qc(prefix + '.walker.qc.tsv')
        e = self.exp['epsilon']
        self.assertEqual(int(qc['ghet_phase_pairs_compared']), e['phase_pairs_compared'])
        self.assertAlmostEqual(float(qc['ghet_phase_agreement']), e['phase_agreement'], places=5)
        # the phased VCF changes WS only where it joins read-backed blocks (S15)
        a = read_txt(prefix + '.walker.txt')
        b = read_txt(self.run_walker('default') + '.walker.txt')
        for pos in a:
            if pos != self.exp['S15']['pos']:
                self.assertEqual(a[pos]['WS'], b[pos]['WS'], pos)

    def eps(self, name):
        return float(read_qc(self.run_walker(name) + '.walker.qc.tsv')['epsilon'])

    def test_pooling_read_backed(self):
        txt = read_txt(self.run_walker('default') + '.walker.txt')
        e = self.eps('default')
        r = self.row(txt, 'S14')
        self.assertEqual(int(r['haplotype_blocks']), 1)
        self.assertEqual(int(r['read_backed_blocks']), 1)
        self.assertAlmostEqual(float(r['WS']), walker.ws_haplotype(6, 0, 0, 6, e), places=3)
        self.assertAlmostEqual(float(r['WS_ghet_mean']), walker.ws_haplotype(3, 0, 0, 3, e), places=3)
        self.assertGreater(float(r['WS']), float(r['WS_ghet_mean']))
        r = self.row(txt, 'S15')
        self.assertEqual(int(r['haplotype_blocks']), 2)
        self.assertAlmostEqual(float(r['WS']), walker.ws_haplotype(2, 0, 0, 2, e), places=3)

    def test_pooling_joined_by_phase(self):
        prefix = self.run_walker('phased', '--phased-vcf', os.path.join(self.fx, 'phased.vcf.gz'))
        r = self.row(read_txt(prefix + '.walker.txt'), 'S15')
        e = self.eps('phased')
        self.assertEqual(int(r['haplotype_blocks']), 1)
        self.assertEqual(int(r['blocks_joined_by_phase']), 2)
        self.assertAlmostEqual(float(r['WS']), walker.ws_haplotype(4, 0, 0, 4, e), places=3)

    def test_no_pooling(self):
        txt = read_txt(self.run_walker('nopool', '--no-ghet-pooling') + '.walker.txt')
        r = self.row(txt, 'S14')
        self.assertEqual(r['WS'], r['WS_ghet_mean'])

    def test_ghet_sample_normal(self):
        txt = read_txt(self.run_walker('normal', '--ghet-sample', 'NORMAL') + '.walker.txt')
        r = self.row(txt, 'S16')
        self.assertEqual(int(r['n_cis']), self.exp['S16']['normal_n_cis'])
        self.assertNotEqual(r['WS'], 'NA')

    @unittest.skipUnless(HAVE_MPL, 'matplotlib not installed')
    def test_pdf(self):
        prefix = self.run_walker('pdf', '--reference', os.path.join(self.fx, 'ref.fa'), '--profile-min-variants', '1',
                                 '--signatures', os.path.join(self.fx, 'signatures.tsv'), '--signatures-exclude',
                                 'SBSblood', '--burden', '--burden-blocks', '6', '--burden-block-size', '20000',
                                 formats=('vcf', 'pdf'))
        self.assertGreater(os.path.getsize(prefix + '.walker.qc.pdf'), 10_000)

    @unittest.skipUnless(HAVE_PYVCF, "Walker 2.2.0 needs the PyVCF API ('vcf' module, e.g. PyVCF3)")
    def test_legacy_matches_2_2_0(self):
        """With all switches set to 2.x behaviour, 3.0.0 reproduces 2.2.0 where 2.2.0 had no bug."""
        prefix3 = self.run_walker('legacy', '--legacy-scoring', '--no-mate-linkage', '--min-mapq', '0', '--min-bq',
                                  '0', '--include-improper-pairs', '--bin-size', '10000000')
        old = os.path.join(self.tmp, 'v2_2_0')
        os.makedirs(old, exist_ok=True)
        src = subprocess.run(['git', '-C', ROOT, 'show', 'v2.2.0:walker.py'], capture_output=True, text=True,
                             check=True).stdout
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
        v3, _ = read_vcf(prefix3 + '.walker.vcf')
        # S5 (overlapping mates), S6 (supplementary), S7/S8 (indel branches) differ by design
        for name in ('S1', 'S2', 'S3', 'S4', 'S10', 'S12'):
            pos = self.exp[name]['pos']
            a, b = ws_of(v2[pos]), ws_of(v3[pos])
            if a is None or b is None:
                self.assertEqual(a, b, name)
            else:
                self.assertAlmostEqual(a, b, delta=1e-3 * max(1.0, abs(a)), msg=name)


if __name__ == '__main__':
    unittest.main()
