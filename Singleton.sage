# ================================= #
# implementation of Singleton bound #
#             for d and t           #
# ================================= #


def d_Singleton(q, ns, lams, d, debug = 0):
    """
    Singleton-like bound for minimum distance

    Input:
        q:      field size
        ns:     list of block lengths
        lams:   list of lambda values in increasing order
        d:      minimum weighted-Hamming distance

    Output:
        kmax:   upper bound on achievable dimension
    """

    m = len(ns)
    n = sum(ns[ell] for ell in range(m))

    d_cur = 0

    for ell in range(m):
        for i in range(ns[ell]):
            d_cur += lams[ell]

            if d_cur >= d:
                r = sum(ns[l] for l in range(ell)) + i 
                return n - r


def t_Singleton(q, ns, lams, t, debug = 0):
    """
    Singleton-like bound for error-correction capability

    Input:
        q:      field size
        ns:     list of block lengths
        lams:   list of lambda values in increasing order
        t:      error-correction capability

    Output:
        kmax:   upper bound on achievable dimension
    """

    m = len(ns)
    n = sum(ns[ell] for ell in range(m))

    # compute ball

    B = [ ([],0) ]

    for ell in range(m):
        B_next = []
        for i in range(ns[ell]+1):
            for b in B:
                b0 = [b[0][l] for l in range(ell)] + [i]
                b1 = b[1]+lams[ell]*i

                if b1 <= t:
                    B_next.append((b0, b1))
            
        B = deepcopy(B_next)

    if debug: print(B)

    # compute delta ball
    A = []
    for b in B:
        for b_ in B:
            a0 = [min(ns[ell], b[0][ell]+b_[0][ell]) for ell in range(m)]
            a1 = sum(lams[ell]*a0[ell] for ell in range(m))
            a = (a0, a1)

            if a not in A:
                A.append(a)

    if debug: print(A)

    A.sort(reverse = True)

    a = A[0]

    r = sum(a[0][ell] for ell in range(m))

    return n-r


