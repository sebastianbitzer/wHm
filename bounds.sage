load('LP_m2.sage')
load('LP_m3.sage')
load('SCB.sage')
load('Singleton.sage')
load('SPB.sage')

def d_bound(bound_type, q, ns, lams, d, debug = 0):
    """
    implementation of bounds on the maximum code dimension for given minimum distance

    Input: 
        bound_type: the type of bound, needs to be "SPB", "SCB", "Singleton", or "LP".
        q:          field size
        ns:         list of block lengths
        lams:       list of scaling coefficients
        d:          minimum distance of code
        debug:      debug mode

    Output:
        kmax or kmin: upper or lower bound on dimension of maximal code
    """

    m = len(ns)
    assert len(lams) == m, f"number of scaling coefficients ({len(lams)}) does not match number of blocks ({len(ns)})"
    assert bound_type in ["SPB", "SCB", "Singleton", "LP"], f"{bound_type} bound not implemented"

    # sort according to lams
    ns = [n_i for _, n_i in sorted(zip(lams, ns))]

    if bound_type == "SCB":
        # GV / Sphere-Covering Bound
        kmin = d_SC(q, ns, lams, d, debug)
        return kmin

    else:
        if bound_type == "SPB":
            kmax = d_SP(q, ns, lams, d, debug)

        elif bound_type == "Singleton":
            kmax = d_Singleton(q, ns, lams, d, debug)

        elif bound_type == "LP":
            assert m <= 2, f"m={m}, but LP bound only implenented for m <= 3"

            if m == 2:
                kmax = d_LP_m2(q, ns, lams, d, debug)
            elif m == 3:
                kmax = d_LP_m3(q, ns, lams, d, debug)

        return kmax
    

def t_bound(bound_type, q, ns, lams, t, naive = 0, debug = 0):
    """
    implementation of bounds on the maximum code dimension for given error-correction capability

    Input: 
        bound_type: the type of bound, needs to be "SPB", "SCB", "Singleton", or "LP".
        q:          field size
        ns:         list of block lengths
        lams:       list of scaling coefficients
        t:          error-correction capability of code
        naive:      bound via the minimum distance instead
        debug:      debug mode

    Output:
        kmax or kmin: upper or lower bound on dimension of maximal code
    """

    m = len(ns)
    assert len(lams) == m, f"number of scaling coefficients ({len(lams)}) does not match number of blocks ({len(ns)})"
    assert bound_type in ["SPB", "SCB", "Singleton", "LP"], f"{bound_type} bound not implemented"

    # sort according to lams
    ns = [n_i for _, n_i in sorted(zip(lams, ns))]
    lams.sort()


    if naive:
        if bound_type == "SCB":
            d = sufficient_d(t,lams)
        else:
            d = needed_d(t, lams)

        if debug: print(f'd = {d}')

        wmax = sum(lams[ell]*ns[ell] for ell in range(m))
        if d > wmax:
            return 0
        else:
            return d_bound(bound_type, q, ns, lams, d, debug)


    if bound_type == "SCB":
        # GV / Sphere-Covering Bound
        kmin = t_SC(q, ns, lams, t, debug)
        return kmin

    else:
        if bound_type == "SPB":
            kmax = t_SP(q, ns, lams, t, debug)

        elif bound_type == "Singleton":
            kmax = t_Singleton(q, ns, lams, t, debug)

        elif bound_type == "LP":
            assert m <= 2, f"m={m}, but LP bound only implenented for m <= 3"

            if m == 2:
                kmax = t_LP_m2(q, ns, lams, t, debug)
            elif m == 3:
                kmax = t_LP_m3(q, ns, lams, t, debug)

        return kmax


def needed_d(t, lams):
    """
    minimum required d such that a code with error-correction capability t can exist.

    Input:
        t:      target error correction capability
        lams:   list of scaling coefficients

    Output:
        minimum required d
    """

    return max(2*(t+1) - max(lams), 1)

def sufficient_d(t,lams):
    """
    sufficient d such that any code with minimum distance d has error-correction capability t.

    Input:
        t:      target error correction capability
        lams:   list of scaling coefficients

    Output:
        sufficient d
    """

    return 2*t+1

