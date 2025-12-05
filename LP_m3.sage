def wHm_Kraw_m3(q,n,i,l):
    """
    weighted-Hamming-metric Krawtchouk coefficient for m = 3

    Input:
        q:  field size
        n1: size of block 1
        n2: size of block 2
        i1: Hamming weight of block 1
        i2: Hamming weight of block 2
        i3: Hamming weight of block 3
        l1: Hamming weight of block 1, dual 
        l2: Hamming weight of block 2, dual
        l3: Hamming weight of block 3, dual

    Output:
        weighted-Hamming-metric Krawtchouk coefficient  
        
    """
    m = len(n)
    return prod(H_Kraw(q,n[s],i[s],l[s]) for s in range(m))    
    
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

def d_LP_m3(q, ns, lams, d, debug = 0):
    """
    Linear Programming (LP) bound for the minimum distance of a weighted-Hamming-metric code with m = 3

    Input:
        q:      field size
        ns:     list of block lengths
        lams:   list of lambda values in increasing order
        d:      minimum weighted-Hamming distance

    Output:
        kmax:   maximum dimension according to the LP-like bound
    """
    n1 = ns[0]
    n2 = ns[1]
    n3 = ns[2]

    lam1 = lams[0]
    lam2 = lams[1]
    lam3 = lams[2]


    p = MixedIntegerLinearProgram(maximization=True,solver="GLPK")
    W = p.new_variable(real=True, nonnegative=True)
    #W = p.new_variable(integer=True, nonnegative=True)
    p.set_objective(p.sum(p.sum(p.sum(W[i1,i2,i3] for i3 in range(n3+1)) for i2 in range(n2+1)) for i1 in range(n1+1)))
    p.add_constraint(W[0,0,0]==1)
    for i1 in range(n1+1):
        for i2 in range(n2+1):
            for i3 in range(n3+1):
                p.add_constraint(W[i1,i2,i3] >= 0)
                if i1*lam1+i2*lam2+i3*lam3 !=0 and i1*lam1+i2*lam2+i3*lam3 < d: 
                    #print(i1,i2)
                    p.add_constraint(W[i1,i2,i3] == 0)

    for ell1 in range(0,n1+1):
        for ell2 in range(0,n2+1):
            for ell3 in range(0,n3+1):
                sumi=0
                for i1 in range(0,n1+1):
                    for i2 in range(0,n2+1):
                        for i3 in range(n3+1):
                            sumi=(sumi + wHm_Kraw_m3(q,ns,[ell1,ell2,ell3],[i1,i2,i3])*W[i1,i2,i3])              
                p.add_constraint(sumi >= 0)
    M=p.solve()  
    kmax = N(log(M,q))
    return kmax


def t_LP_m3(q, ns, lams, t, debug = 0):
    """
    Linear Programming (LP) bound for the error-correction capability of a weighted-Hamming-metric code with m = 3

    Input:
        q:      field size
        ns:     list of block lengths
        lams:   list of lambda values in increasing order
        tau:    error-correction capability

    Output:
        kmax:   maximum dimension according to the LP-like bound
    """
    n1 = ns[0]
    n2 = ns[1]
    n3 = ns[2]

    lam1 = lams[0]
    lam2 = lams[1]
    lam3 = lams[2]

    block_wts = []

    for i1 in range(0,n1+1):
        for i2 in range(0,n2+1):
            for i3 in range(0,n3+1):
                if i1*lam1 + i2*lam2 + i3*lam3 <= t:
                    block_wts.append( (i1, i2, i3) )
                else:
                    break

    Blam = [[[0 for _ in range(n3+1)] for _ in range(n2+1)] for _ in range(n1+1)]

    for i in block_wts:
        i1, i2, i3 = i

        for j in block_wts:
            j1, j2, j3 = j

            for a1 in range(min(i1+j1,n2)+1):
                for a2 in range(min(i2+j2,n2)+1):
                    for a3 in range(min(i3+j3,n3)+1):
                        Blam[a1][a2][a3] = 1

    p = MixedIntegerLinearProgram(maximization=True,solver="GLPK")
    W = p.new_variable(real=True, nonnegative=True)
    #W = p.new_variable(integer=True, nonnegative=True)
    p.set_objective(p.sum(p.sum(p.sum(W[i1,i2,i3] for i3 in range(n3+1)) for i2 in range(0,n2+1)) for i1 in range(0,n1+1)))
    p.add_constraint(W[0,0,0]==1)
    for i1 in range(0,n1+1):
        for i2 in range(0,n2+1):
            for i3 in range(n3+1):
                p.add_constraint(W[i1,i2,i3] >= 0)
                if Blam[i1][i2][i3] and not (i1==0 and i2==0 and i3==0): 
                    p.add_constraint(W[i1,i2,i3] == 0)

    for ell1 in range(0,n1+1):
        for ell2 in range(0,n2+1):
            for ell3 in range(n3+1):
                sumi=0
                for i1 in range(0,n1+1):
                    for i2 in range(0,n2+1):
                        for i3 in range(n3+1):
                            sumi=(sumi + wHm_Kraw_m3(q,ns,[ell1,ell2, ell3] ,[i1,i2,i3])*W[i1,i2,i3])              
                p.add_constraint(sumi >= 0)
    M=p.solve()  
    kmax = N(log(M,q))
    return kmax
