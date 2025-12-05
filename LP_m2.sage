# ========================================= #
# implementation of Linear Progamming bound #
#                for d and t                #
# ========================================= #


def wHm_Kraw(q,n1,n2,i1,i2,l1,l2):
    """
    weighted-Hamming-metric Krawtchouk coefficient for m = 2

    Input:
        q:  field size
        n1: size of block 1
        n2: size of block 2
        i1: Hamming weight of block 1
        i2: Hamming weight of block 2
        l1: Hamming weight of block 1, dual 
        l2: Hamming weight of block 2, dual

    Output:
        weighted-Hamming-metric Krawtchouk coefficient    
    """

    return H_Kraw(q,n1,i1,l1)*H_Kraw(q,n2,i2,l2)    
    
def H_Kraw(q,n,i,l):
    """
    Hamming-metric Krawtchouk coefficient

    Input:
        q:  field size
        n:  block size
        i:  Hamming weight 
        l:  Hamming weight, dual 

    Output
        Hamming-metric Krawtchouk coefficient
    """

    return sum((q-1)^(i-j)*(-1)^j*binomial(l,j)*binomial(n-l,i-j) for j in range(i+1))    

def d_LP_m2(q, ns, lams, d, debug = 0):
    """
    Linear Programming (LP) bound for the minimum distance of a weighted-Hamming-metric code with m = 2

    Input:
        q:      field size
        ns:     list of block lengths
        lams:   list of lambda values in increasing order
        d:      minimum weighted-Hamming distance

    Output:
     kmax:   maximum dimension according to the LP-like bound
    """
    assert len(ns) <= 2, "LP bound only implemented for m<=2"

    n1 = ns[0]
    n2 = ns[1]

    lam1 = lams[0]
    lam2 = lams[1]

    p = MixedIntegerLinearProgram(maximization=True,solver="GLPK")
    W = p.new_variable(real=True, nonnegative=True)
    #W = p.new_variable(integer=True, nonnegative=True)
    p.set_objective(p.sum(p.sum(W[i1,i2] for i2 in range(0,n2+1)) for i1 in range(0,n1+1)))
    p.add_constraint(W[0,0]==1)
    for i1 in range(0,n1+1):
        for i2 in range(0,n2+1):
            p.add_constraint(W[i1,i2] >= 0)
            if i1*lam1+i2*lam2 !=0 and i1*lam1+i2*lam2 < d: 
                #print(i1,i2)
                p.add_constraint(W[i1,i2] == 0)

    for ell1 in range(0,n1+1):
        for ell2 in range(0,n2+1):
            sumi=0
            for i1 in range(0,n1+1):
                for i2 in range(0,n2+1):
                    sumi=(sumi + wHm_Kraw(q,n1,n2,ell1,ell2,i1,i2)*W[i1,i2])              
            p.add_constraint(sumi >= 0)
    M=p.solve()  
    kmax = N(log(M,q))
    return kmax


def t_LP_m2(q, ns, lams, t, debug = 0):
    """
    Linear Programming (LP) bound for the error-correction capability of a weighted-Hamming-metric code with m = 2

    Input:
        q:      field size
        ns:     list of block lengths
        lams:   list of lambda values in increasing order
        tau:    error-correction capability

    Output:
        ccording to the LP-like bound
    """
    assert len(ns) <= 2, "LP bound only implemented for m<=2"

    n1 = ns[0]
    n2 = ns[1]

    lam1 = lams[0]
    lam2 = lams[1]

    block_wts = []

    for i1 in range(0,n1+1):
        for i2 in range(0,n2+1):
            if i1*lam1 + i2*lam2 <= t:
                block_wts.append( (i1,i2) )
            else:
                break
            
    Blam = zero_matrix(n1+1,n2+1)

    for i in block_wts:
        i1, i2 = i

        for j in block_wts:
            j1, j2 = j

            for a1 in range(min(i1+j1,n2)+1):
                for a2 in range(min(i2+j2,n2)+1):
                    Blam[a1,a2] = 1
                    

    if debug: print(Blam)

    p = MixedIntegerLinearProgram(maximization=True,solver="GLPK")
    W = p.new_variable(real=True, nonnegative=True)
    #W = p.new_variable(integer=True, nonnegative=True)
    p.set_objective(p.sum(p.sum(W[i1,i2] for i2 in range(0,n2+1)) for i1 in range(0,n1+1)))
    p.add_constraint(W[0,0]==1)

    for i1 in range(0,n1+1):
        for i2 in range(0,n2+1):
            p.add_constraint(W[i1,i2] >= 0)
            if Blam[i1,i2] and not (i1==0 and i2==0):
                p.add_constraint(W[i1,i2] == 0)

    for ell1 in range(0,n1+1):
        for ell2 in range(0,n2+1):
            sumi=0
            for i1 in range(0,n1+1):
                for i2 in range(0,n2+1):
                    sumi=(sumi + wHm_Kraw(q,n1,n2,ell1,ell2,i1,i2)*W[i1,i2])              
            p.add_constraint(sumi >= 0)
    M=p.solve()  
    kmax = N(log(M,q))
    return kmax