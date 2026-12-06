"""
Minimal FROG conformance tests for the offline curator (standard library unittest).

    python -m unittest test_offline_curator   (from the offline-curator directory)

Uses ../test-models/general/e_coli_core.xml and whichever solver CBMPy selects (CPLEX or GLPK).

"""
import os, sys, json, shutil, hashlib, tempfile, subprocess, unittest
import cbmpy
from app import cbmpycurator as CBCR

cDir = os.path.dirname(os.path.abspath(__file__))
MODEL = os.path.join(cDir, '..', 'test-models', 'general', 'e_coli_core.xml')


def readTSV(fpath):
    with open(fpath) as F:
        return [l.rstrip('\n').split('\t') for l in F]


class TestReports(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        # the test functions read metadata.json from the parent of the result directory
        with open(os.path.join(self.tmp, 'metadata.json'), 'w') as F:
            F.write('{}')
        self.result = os.path.join(self.tmp, 'result')
        self.m = cbmpy.readSBML3FBC(MODEL)
        self.m.setName('e_coli_core.xml')

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def runAll(self):
        CBCR.testObjective(self.m, self.result, tool_id='cbmpy')
        CBCR.testFVA(self.m, self.result, tool_id='cbmpy')
        CBCR.testGeneDeletion(self.m, self.result, tool_id='cbmpy')
        CBCR.testReactionDeletion(self.m, self.result, tool_id='cbmpy')
        return [readTSV(os.path.join(self.result, f)) for f in
                ('01_objective.tsv', '02_fva.tsv', '03_gene_deletion.tsv', '04_reaction_deletion.tsv')]

    def test_every_objective(self):
        # FROG: entries for each objective in the model, not only the active one
        self.m.createObjectiveFunction('R_EX_ac_e', active=False, delete_current_obj=False)
        objectives = sorted(o.getId() for o in self.m.objectives)
        self.assertEqual(len(objectives), 2)
        for table in self.runAll():
            self.assertEqual(sorted(set(r[1] for r in table[1:])), objectives)
        self.assertEqual(self.m.getActiveObjective().getId(), 'obj')

    def test_infeasible(self):
        # FROG: infeasible -> status infeasible and an empty value; no FVA entries
        self.m.setReactionLowerBound('R_ATPM', 500.0)
        obj, fva, genes, rxns = self.runAll()
        self.assertEqual(obj[1][2:], ['infeasible', ''])
        self.assertEqual(len(fva), 1)
        for table in (genes, rxns):
            for r in table[1:]:
                self.assertEqual(r[-1] == '', r[-2] == 'infeasible', r)
        # removing ATPM's lower bound makes the model feasible again
        self.assertEqual([r[3] for r in rxns if r[2] == 'R_ATPM'], ['optimal'])

    def test_complete_tables(self):
        # one row per reaction/gene; deleting a reaction without flux keeps the wild-type optimum
        obj, fva, genes, rxns = self.runAll()
        self.assertEqual(len(fva) - 1, len(self.m.getReactionIds()))
        self.assertEqual(len(genes) - 1, len(self.m.getGeneIds()))
        wt = float(obj[1][3])
        self.assertAlmostEqual(float([r for r in rxns if r[2] == 'R_FRUpts2'][0][4]), wt, places=5)
        for r in fva[1:]:
            self.assertEqual(r[4], 'optimal')


class TestOfflineCurator(unittest.TestCase):
    def test_metadata(self):
        # FROG metadata: runs without CPLEX, no properties outside the schema, model_md5 of the current file
        tmp = tempfile.mkdtemp()
        try:
            mfile = os.path.join(tmp, 'e_coli_core.xml')
            meta = os.path.join(tmp, 'result-e_coli_core', 'metadata.json')
            for content in (b'', b'\n'):
                with open(MODEL, 'rb') as F, open(mfile, 'wb') as G:
                    G.write(F.read() + content)
                subprocess.run([sys.executable, 'offline_curator.py', mfile], cwd=cDir, check=True,
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                with open(meta) as F:
                    mdata = json.load(F)
                with open(mfile, 'rb') as F:
                    self.assertEqual(mdata['model_md5'], hashlib.md5(F.read()).hexdigest())
            self.assertNotIn('frog_curators', mdata)
            self.assertEqual(mdata['software']['solver']['name'], cbmpy.__CBCONFIG__['SOLVER_ACTIVE'])
            self.assertNotEqual(mdata['software']['solver']['version'], 'unknown')
        finally:
            shutil.rmtree(tmp)


if __name__ == '__main__':
    unittest.main()
