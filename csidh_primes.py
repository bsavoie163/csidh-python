import sympy

def is_csidh(n):
    return n == 3 or (n>2 and (((n+1)//4) % 2 ==1) and set((sympy.factorint((n+1)//4)).values()) == {1} and (n % 4 == 3))

def is_csidh_prime(n):
    return sympy.isprime(n) and is_csidh(n)

def li_primes(n):
    return set((sympy.factorint((n+1)//4)).keys())

def csidh_primes_up_to(N):
    """Return list of all csidh primes ≤ N"""
    return [p for p in sympy.primerange(1,N+1) if is_csidh(p)]

def get_csidh_prime():
    """Interactive prompt for CSIDH prime input."""
    while True:
        try:
            prime = int(input("Enter a CSIDH prime p = "))
            
            if not sympy.isprime(prime):
                print(f"{prime} is not a prime number.")
                continue
                
            if not is_csidh(prime):
                print(f"{prime} is prime but not a valid CSIDH prime. For a list of CSIDH primes, run csidh_primes.py")
                continue
                
            print(f"Valid CSIDH prime: {prime}")
            return prime
            
        except ValueError:
            print("Please enter a valid integer. For a list of CSIDH primes, run csidh_primes.py")


def main():
    N = int(input("Find the CSIDH primes p = 4 l_1 ... l_n -1 up to N, where N = "))
    csidh_primes = csidh_primes_up_to(N)    
    if N<501:
        print(csidh_primes)
    max_M = max([len(list(li_primes(p))) for p in csidh_primes])
    print(f"The largest n achieved is n = {max_M}")

    M = int(input("Now we will list the CSIDH primes p = 4 l_1 ... l_n -1 up to N with n = "))
    csidh_primes_n = [p for p in csidh_primes if len(list(li_primes(p)))==M]
    print(f"CSIDH primes up to {N} with n = {M}: {csidh_primes_n}")
    print(f"Count: {len(csidh_primes_n)}")

    prime = int(input("Enter p to see its CSIDH form: "))
    li_primes_list = sorted(list(li_primes(prime)))
    n = len(li_primes_list)
    concat_li = ''.join(str(li_primes_list[i])+" * " for i in range(0,n -1)) + str(li_primes_list[n-1])
    print(f" p = {prime} = 4 * {concat_li} -1.")

if __name__ == "__main__":
    main()
