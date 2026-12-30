"""Test the formula for changing roots and Lemma 7 on every reduced seed through size five."""
from functools import lru_cache
from itertools import permutations, product
from reproduce import expand_one, shared_cuts, reflect, move_cuts, mutate, require

def rotate(p,r):
    n = len(p)+1
    s = (n,)+p
    v = abs(s[r])
    eps = 1 if s[r]>0 else -1
    return tuple(eps*(1 if x>0 else -1)*((abs(x)-v)%n)
                 for x in (s[(r+eps*i)%n] for i in range(1,n)))

def orbit(p):
    for i in range(len(p)+1):
        q = rotate(p,i)
        yield q
        yield reflect(q)

@lru_cache(None)
def canonical(p):
    return min(orbit(p))

def predecessors(p):
    result = set()
    for x in range(len(p)+2):
        q = expand_one(p,x)
        cut, = shared_cuts(q)
        for m in move_cuts(len(q)):
            if cut in m:
                w = mutate(q,m)
                if not shared_cuts(w):
                    result.add(canonical(w))
    return result

def main():
    for n in range(1,6):
        known = {}
        count = 0
        for perm in permutations(range(1,n+1)):
            for signs in product((-1,1),repeat=n):
                p = tuple(x*y for x,y in zip(perm,signs))
                if shared_cuts(p):
                    continue
                count += 1
                key = canonical(p)
                require(all(not shared_cuts(q) and canonical(q)==key for q in orbit(p)), str(p))
                found = predecessors(p)
                require(known.setdefault(key,found)==found, f"orbit mismatch for {p}")
        print(n,count,len(known),flush=True)

if __name__=="__main__":
    main()
