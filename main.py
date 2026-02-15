from csidh_primes import li_primes, get_csidh_prime
from isogenies import isogeny_walk
from keys import get_secret_key
from csidh_graph import csidh_graph

prime = get_csidh_prime()
li_primes_list = sorted(list(li_primes(prime)))
n = len(li_primes_list)
concat_li = ''.join(str(li_primes_list[i])+" * " for i in range(0,n -1)) + str(li_primes_list[n-1])
print(f"The primes l_1, ..., l_n which satisfy p = 4 l_1 ... l_n -1 are {li_primes(prime)}, i.e. {prime} = 4 * {concat_li} - 1.")
print("")


secret_key = get_secret_key(n)

public_key = isogeny_walk(prime, secret_key)
print(f"Alice's public key: {public_key}")

if prime < 800:
    graph_yes = input(f"Do you want the csidh graph for prime = {prime}? Enter Y or N: ")
    if graph_yes == "Y":
        csidh_graph(prime)