load('bounds.sage')

q = 2
q = 7
ns   = [7,7]
lams = [1,2]
m = len(ns)
wmax = sum(ns[l]*lams[l] for l in range(m))

bound_type = "SPB"
bound_type = "Singleton"
bound_type = "LP"
bound_type = "SCB"

debug = 0
#debug = 1
naive = 0
naive = 1

print(f'% {bound_type} (naive = {naive})')

# bounds on error-correction capability
print(f'% bound on t')
print(f'% t k')
for t in range(wmax):
    k = t_bound(bound_type, q, ns, lams, t, naive, debug)
    
    if bound_type == "SCB": k_int = ceil(k-1e-8)
    else:                   k_int = floor(k+1e-8)
    
    print(f'{t} {k_int}\\\\ %{k}')

    if k_int == 0:
        break


# bounds on minimum distance
print(f'% bound on d')
print(f'% d k')
for d in range(1,wmax+1):
    k =  d_bound(bound_type, q, ns, lams, d, debug)

    if bound_type == "SCB": k_int = ceil(k-1e-8)
    else:                   k_int = floor(k+1e-8)
    
    print(f'{d} {k_int}\\\\ %{k}')

    if k_int == 0:
        break