import random
import unittest
from fractions import Fraction as Q
from labeled_potential_cycles import PotentialSpace

def full_rank(rows):
    rows=[list(map(Q,row)) for row in rows]
    rank=0
    for c in range(len(rows[0]) if rows else 0):
        ix=next((ix for ix in range(rank,len(rows)) if rows[ix][c]),None)
        if ix is None:
            continue
        rows[rank],rows[ix]=rows[ix],rows[rank]
        for ix in range(rank+1,len(rows)):
            v=rows[ix][c]/rows[rank][c]
            rows[ix]=[a-v*b for a,b in zip(rows[ix],rows[rank])]
        rank+=1
    return rank

class Checks(unittest.TestCase):
    def valid(self, w, edges, query):
        self.assertIsNotNone(w)
        for r,c,t in edges:
            self.assertEqual(w.rows[r]+w.columns[c], w.colors[t])
        self.assertNotEqual(sum(a*w.colors[k] for k,a in query.items()),0)

    def test_rectangle(self):
        edges=[(0,0,0),(0,1,1),(1,0,2),(1,1,3)]
        p=PotentialSpace(edges)
        self.assertEqual(p.rank,1)
        self.assertTrue(p.implies({0:2,1:-2,2:-2,3:2}))
        self.valid(p.counterexample({0:Q(3,5)}), edges, {0:Q(3,5)})

    def test_parallel_and_disconnected(self):
        edges=[(1,1,0),(1,1,1),(2,2,3),(2,3,4)]
        p=PotentialSpace(edges,colors=(2,5))
        self.assertTrue(p.implies({0:2,1:-2}))
        self.assertFalse(p.implies({3:2,4:-2}))
        self.valid(p.counterexample({2:1,5:3}),edges,{2:1,5:3})

    def test_validation(self):
        with self.assertRaises(ValueError):
            PotentialSpace([(0,0,-1)])
        with self.assertRaises(ValueError):
            PotentialSpace([]).implies({0:1})
        with self.assertRaises(TypeError):
            PotentialSpace([],colors=[0]).implies({0:0.5})

    def test_full_equation_differential(self):
        rng=random.Random(513)
        for _ in range(450):
            a,b,c=(rng.randrange(1,5) for _ in range(3))
            edges=[(rng.randrange(a),rng.randrange(b),rng.randrange(c))
                   for _ in range(rng.randrange(14))]
            full=[]
            for i,j,k in edges:
                r=[0]*(a+b+c)
                r[i]=r[a+j]=1
                r[a+b+k]=-1
                full.append(r)
            q={k:Q(rng.randrange(-3,4),rng.randrange(1,5)) for k in range(c)}
            exact=full_rank(full)==full_rank(full+[[0]*(a+b)+list(q.values())])
            p=PotentialSpace(edges,colors=range(c))
            w=p.counterexample(q)
            self.assertEqual(w is None,exact)
            if w is not None:
                self.valid(w,edges,q)

if __name__=="__main__":
    unittest.main()
