import random

def modular_inverse(a,p):
    return(pow(a,-1,p))

def is_quadratic_residue(a,p):
    """
    Check if a is a quadratic residue modulo p using Euler's criterion.
    
    Returns True if there exists y such that y² ≡ a (mod p).
    """
    if a % p == 0:
        return True
    else:
        return pow(a, (p-1)//2, p) == 1
    
class MontgomeryCurve:
    """
    Montgomery curve: y² = x³ + A*x² + x over F_p.
    """
    def __init__(self,A,p):
        self.A = A % p
        self.p = p
            
    def random_point_x(self,twist = 0):
        """
        Generate a random point on E_A or its quadratic twist. 
        
        The twist parameter determines whether to sample from E_A (if twist = 0) or its quadratic twist (if twist = 1).
        """
        while True:
            twist_bool = not bool(twist)
            x = random.randrange(1,self.p)
            RHS = (pow(x,3,self.p) + self.A*x**2 + x) % self.p
            # If twist = 0, then the RHS must be a quadratic residue to get a point on E_A. 
            # If twist = 0, then the RHS must not be a quadratic residue to get a point on the twist of E_A.
            if is_quadratic_residue(RHS, self.p) == twist_bool:
                return ProjectiveX(self.A, self.p, x, 1)
        
    def find_kernel_point(self, l,twist = 0, max_attempts=100):
        """
        Find a point of order l on E_A (or its twist).
        
        Repeatedly samples random points and multiplies by the cofactor (p+1)/l to obtain the point at infinity or a point of order l.
        """  
        attempts = 0
        AA = ((self.A+2)*modular_inverse(4,self.p)) % self.p 
        M = (self.p+1)//l
        while attempts < max_attempts:
            attempts += 1
            R = self.random_point_x(twist)
            P = R.multiply_x_only(AA, M)
            if P.Z != 0:
                return P
    
        raise RuntimeError(f"Failed after {max_attempts} attempts")

    def kernel_x_values(self,l,twist):
        """
        Generate all points in the kernel of an l-isogeny.
        If twist = 0, this kernel is in E_A(F_p).
        If twist = 1, this kernel is in E_A(F_{p^2}\F_p).
        
        For an isogeny of degree l, the kernel has size l. 
        This function returns the projective x-values of the points of this kernel (excluding the point at infinity).
        """
        kers = {}
        AA = ((self.A+2)*modular_inverse(4,self.p)) % self.p 
        d = (l-1)//2
        x = self.find_kernel_point(l,twist,100)
        if d == 1: 
            kers = [x]
        else:
            x1 = x
            x2 = x1.double_x_only(AA)
            x_values = [x1,x2]
            for j in range(1,d-1):
                x2_before = x2
                x2 = x2.add_x_only(x,x1)
                x_values.append(x2)
                x1 = x2_before
            kers = x_values
        return kers
    
    def Fp_points(self):
        """
        Enumerate all F_p-points on E_A by brute force.
        
        WARNING: Only for small primes (p < 1000).
        """
        points = []
        for x in range(self.p):
            RHS = (pow(x,3,self.p) + self.A*x**2 +x) % self.p
            for y in range(self.p):
                LHS = pow(y,2,self.p)
                if LHS == RHS:
                    points.append((x,y))
        return points
    
    def is_supersingular(self):
        """
        Check if the curve is supersingular by point counting.
        
        WARNING: Only for small primes (p < 1000). 
        """

        # First check the discriminant condition for supersingular Montgomery curves
        if (self.A * self.A - 4) % self.p == 0:
            return False
        
        # Count points (only feasible for small p)
        point_count = len(self.Fp_points())
        
        # Supersingular curves over F_p have exactly p+1 points
        return point_count == self.p 
    
class ProjectiveX:
    """
    Point on a Montgomery curve in projective coordinates (X:Z).
    
    Represents the affine point (X/Z, y). 
    Projective coordinates avoid modular inversions during point arithmetic.
    """
    def __init__(self,A,p,X,Z):
        self.A = A % p
        self.p = p
        self.X = X % p
        self.Z = Z % p

    def add_x_only(self,other,x_diff):
        """
        Computes x(P+Q) from x(P), x(Q), and x(P-Q) where P ≠ Q and P-Q ≠ (0,0). 
        
        Args:
            Q: Another point x(Q)
            x_diff: x(P-Q) in projective coordinates
        
        Returns:
            x(P+Q) in projective coordinates
        """
        V0 = (self.X + self.Z) % self.p
        V1 = (other.X - other.Z) % self.p
        V2 = (self.X - self.Z) % self.p
        V3 = (other.X + other.Z) % self.p
    
        V4 = (V0 * V1) % self.p
        V5 = (V2 * V3) % self.p
    
        XX = (x_diff.Z * pow(V4 + V5,2,self.p)) % self.p
        ZZ = (x_diff.X * pow(V4 - V5,2,self.p)) % self.p
        
        return ProjectiveX(self.A,self.p, XX ,ZZ) 
    
    def double_x_only(self,AA):
        """
        Point doubling: 2P.
        
        AA is the precomputed value (A+2)/4 mod p.
        """
        V0 = (self.X + self.Z) % self.p
        V1 = (self.X - self.Z) % self.p
        V2 = (4 *self.X * self.Z)% self.p
    
        XX = pow(V0,2,self.p)*pow(V1,2,self.p) % self.p
        ZZ = V2*(pow(V1,2,self.p) + AA*V2) % self.p
        
        return ProjectiveX(self.A,self.p, XX ,ZZ) 
    
    def multiply_x_only(self, AA, k):
        """
        Scalar multiplication: kP using Montgomery ladder.
        
        The Montgomery ladder is a constant-time algorithm for scalar multiplication using only x-coordinates.
        
        Args:
            AA: Precomputed (A+2)/4 mod p
            k: Scalar multiplier
        
        Returns:
            x(kP) in projective coordinates
        """
        K = bin(k)[2:] 
        x0 = self
        x1 = self.double_x_only(AA)

        for l in range(1, len(K)):
            if K[l] == '0':
                new_x1 = x1.add_x_only(x0, self) # self is the difference x(P)
                new_x0 = x0.double_x_only(AA)
                x0, x1 = new_x0, new_x1
            else:
                new_x0 = x1.add_x_only(x0, self)
                new_x1 = x1.double_x_only(AA)
                x0, x1 = new_x0, new_x1
        
        return x0  