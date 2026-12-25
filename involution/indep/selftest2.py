"""self-test: candidate-list search (search_fc) = plain DFS (search) on random sub-instances of a cube, both rule sets"""
import sys, random
import c_search as CS
ctx = CS.Ctx(int(sys.argv[1]), int(sys.argv[2])); rng = random.Random(4); n = 0
for case in range(int(sys.argv[3])):
    m = rng.choice([3, 4, 5]); T = {3: 30, 4: 22, 5: 14}[m]
    orbs = rng.sample(range(len(ctx.rep)), m)
    sel = [(o, sorted(rng.sample(range(len(ctx.types[o])), T))) for o in orbs]
    I, fs = ctx.inst(sel)
    for rule in ('W', 'S'):
        a = I.search(rule)[1]; b = I.search_fc(rule)[1]
        assert a == b, (case, rule, len(a), len(b))
        n += len(a)
    assert CS.S_filter(I, I.search('W')[1]) == I.search('S')[1]
print("search_fc == search on", sys.argv[3], "instances, total leaves compared", n)
