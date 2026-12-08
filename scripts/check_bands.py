"""Minimize the relaxed within-band cost over every allowed split.

The state is the number of sides from which outside keys could still reach
the subproblem. Costs include one unit per pivot, even for a singleton.
"""


def check(limit, maximum):
    pure, one, two = [0], [0], [0]
    for s in range(1, maximum+1):
        # For pure nodes the pivot has rank at most limit. At a mixed node
        # allow an arbitrary pivot and retain all possible outside keys.
        pure.append(s + min(pure[j]+pure[s-1-j] for j in range(min(limit, s))))
        one.append(s + min(pure[j]+one[s-1-j] for j in range(s)))
        two.append(s + min(one[j]+one[s-1-j] for j in range(s)))
        assert s <= two[s] <= one[s] <= pure[s]
        assert 2*limit*pure[s] >= s*s
        assert 9*limit*one[s]**2 >= s**3
        assert 36*limit*two[s]**2 >= s**3
    print(f"L={limit}, s=1..{maximum}, final minima {pure[-1]} {one[-1]} {two[-1]}")


if __name__ == "__main__":
    for bound in (1, 2, 3, 7, 16, 31, 64, 127, 256, 512):
        check(bound, 512)
