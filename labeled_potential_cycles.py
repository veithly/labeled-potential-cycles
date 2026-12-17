"""Exact homogeneous rigidity of color values on a bipartite observation graph."""
from collections import deque
from dataclasses import dataclass
from fractions import Fraction

def _add(a, b, scale=1):
    ans = a.copy()
    for j, x in b.items():
        y = ans.get(j, 0) + scale*x
        if y:
            ans[j] = y
        else:
            ans.pop(j, None)
    return ans

def _dot(a, b):
    return sum((Q*x for j, Q in a.items() if (x:=b.get(j,0))), Fraction(0))

def _check(x):
    if type(x) is not int or x < 0:
        raise ValueError("row, column and color indices must be nonnegative integers")

@dataclass(frozen=True)
class Witness:
    colors: dict[int, Fraction]
    rows: dict[int, Fraction]
    columns: dict[int, Fraction]

class PotentialSpace:
    """A finite set of equations F[color] = row[row_id] + column[col_id].

    Supply any additional unconstrained colors in 'colors'. Row and column
    namespaces are disjoint. Duplicate cells with different colors impose
    an equality, not a replacement.
    """
    def __init__(self, observations, *, colors=()):
        graph = {}
        edges = []
        self.colors = set()
        for c in colors:
            _check(c)
            self.colors.add(c)
        for r,c,k in observations:
            for x in (r,c,k):
                _check(x)
            a,b=(0,r),(1,c)
            self.colors.add(k)
            graph.setdefault(a,[]).append((b,k,-1))
            graph.setdefault(b,[]).append((a,k,1))
            edges.append((a,b,k))
        self._path = {}
        for root in sorted(graph):
            if root in self._path:
                continue
            self._path[root]={}
            todo=deque([root])
            while todo:
                a=todo.popleft()
                for b,k,s in graph[a]:
                    if b not in self._path:
                        self._path[b]=_add(self._path[a],{k:s})
                        todo.append(b)
        self._basis={}
        for a,b,k in edges:
            row=_add(_add(self._path[a],self._path[b],-1),{k:-1})
            row=self._reduce(row)
            if row:
                j=min(row)
                self._basis[j]={i:Fraction(v,row[j]) for i,v in row.items()}

    @property
    def rank(self):
        """Number of independent equality restrictions on the color values."""
        return len(self._basis)

    def _reduce(self, row):
        for j in sorted(self._basis):
            c=row.get(j,0)
            if c:
                row=_add(row,self._basis[j],-c)
        return row

    def counterexample(self, form):
        """Return an exact Witness violating sum(form[k]*F[k]) = 0, or None."""
        query={}
        for k,a in form.items():
            if k not in self.colors:
                raise ValueError("unknown color; declare unconstrained colors explicitly")
            if type(a) not in (int,Fraction):
                raise TypeError("coefficients must be integers or Fractions")
            if a:
                query[k]=Fraction(a)
        rem=self._reduce(query)
        if not rem:
            return None
        x={k:Fraction(k==min(rem)) for k in sorted(self.colors)}
        for j,b in sorted(self._basis.items(),reverse=True):
            x[j] = -_dot(b,x)
        witness=Witness(x,
             {i:_dot(f,x) for (side,i),f in self._path.items() if side==0},
             {i:-_dot(f,x) for (side,i),f in self._path.items() if side==1})
        assert _dot(query,x)
        return witness

    def implies(self, form):
        """Test if the given homogeneous linear equality always holds."""
        return self.counterexample(form) is None
