import io
import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from openpyxl import Workbook
from screen import Bank,screen,batch,r_normal,r_uniform

def csv_bytes(x):
    f=io.StringIO()
    np.savetxt(f,x,delimiter=',',fmt='%.15g')
    return f.getvalue().encode()

class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bank=Bank()
    def hits(self,x,name='test.csv'):
        return screen(name,csv_bytes(x),self.bank)[1]

    def test_archive(self):
        u=np.random.RandomState(42).random(6400)
        book=Workbook()
        for s,a,b in [('SSS',[10,2,3],[35,8,10]),('E-value',[-25.3,-25.3,-25.2],[2.1,4.3,4.3]),('MFE',[-24.1,-23.9],[3.6,3.8])]:
            w=book.create_sheet(s)
            w.append(['value']*len(a))
            for row in np.round(a+u[:,None]*b,2): w.append(row.tolist())
            for _ in range(50): w.append([100]*len(a))
        f=io.BytesIO()
        book.save(f)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            with ZipFile(p/'article.zip','w') as z:
                z.writestr('figure.xlsx',f.getvalue())
                z.writestr('bad.xlsx',b'bad')
                z.writestr('again.xlsx',f.getvalue())
            queue,log=batch(p,p/'out',self.bank)
            self.assertEqual(len(queue),1)
            self.assertEqual(queue[0]['matched_cells'],51200)
            self.assertEqual(sum(h['exact'] for h in queue[0]['evidence']),51200)
            self.assertEqual(len(log),3)
            self.assertIn('error',log[1])
            self.assertIn('duplicate',log[2])

    def test_clip(self):
        for seed,a,b,c in [(30,1.65,.65,.52),(31,1.25,.55,.23)]:
            y=np.maximum(c,a+b*np.random.default_rng(seed).standard_normal(1561)).round(2)
            y[0]=999
            h=self.hits(y)
            print('clip',seed,[(x['cells'],x['exact']) for x in h])
            self.assertTrue(h)
            self.assertEqual(h[0]['n'],1560)

    def test_short(self):
        z=np.random.default_rng(123).standard_normal(638)
        a=np.stack([np.round(20+.455*z[i:i+22],2) for i in [0,22,44,66,88,154,616]],1)
        self.assertFalse(self.hits(a[:,0]))
        self.assertFalse(self.hits(np.repeat(a[:,0:1],8,axis=1)))
        self.assertGreaterEqual(len(self.hits(a)),3)

    def test_r(self):
        np.testing.assert_allclose(r_uniform(1,3),[.26550866,.37212390,.57285336])
        self.assertTrue(self.hits(np.round(.17667+.03*r_normal(123,900)[800:],3)))
        self.assertTrue(self.hits(4-2*r_uniform(777,130)[30:]))

    def test_grid(self):
        x=np.arange(120)*.5+np.random.RandomState(5489).random(3600)[3480:]
        self.assertEqual(self.hits(x)[0]['grid'],.5)

    def test_negatives(self):
        rng=np.random.default_rng(730789)
        a=rng.normal(size=(100,250))
        x=np.random.RandomState(42).random(100)
        x[24:]=rng.random(76)
        self.assertFalse(self.hits(np.c_[a,a.cumsum(0),a.round(1),np.sin(a),x]))
        self.assertFalse(self.hits(np.random.default_rng(42).normal(size=100),'simulated.csv'))

    def test_localization(self):
        z=np.random.RandomState(42).standard_normal(52)
        y=np.column_stack([np.round(a+b*z[o:o+13],3) for o,a,b in [
            (13,.27325810244147974,.07404991149502096),
            (26,.24263188228615512,.05147599425832696),
            (39,.21460533228759482,.07942805047784972)]])
        self.assertEqual(len(self.hits(y)),3)
