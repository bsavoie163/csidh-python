# CSIDH Key Generation Implementation

A Python implementation of the Commutative Supersingular Isogeny Diffie-Hellman (CSIDH) key exchange protocol, featuring key generation, isogeny computation, and graph visualization for educational purposes.

**WARNING**
This implementation is for educational and research purposes only. It is not intended for production use. 

## Overview

This implementation demonstrates the core operations of CSIDH, a post-quantum key exchange algorithm based on isogenies between supersingular elliptic curves. The code provides:

- **Montgomery arithmetic:** x-only differential arithmetic using projective coordinates and the Montgomery ladder
- **Isogeny computation:** using Vélu's formulas as simplified by [CH17, Theorem 1] 
- **Key generation:** via isogeny walks on the CSIDH isogeny graph
- **Graph visualization:**  visualization of the CSIDH isogeny graph for small primes (p < 800)

For primes `p ~ 20,000,000`, the key generation takes approximately 2ms. 

## Installation

Ensure you have Python 3.8+ installed, then install the dependencies:

pip install sympy networkx matplotlib numpy

## Usage 
Run the main script main.py to perform a key exchange and view the isogeny walk. 

The program will:

1. Prompt for a CSIDH prime `p'. These are primes of the form `p = 4·l₁·l₂·...·lₙ - 1` for distinct odd primes l₁, l₂, ... ,lₙ. Run csidh_primes.py to generate CSIDH primes
2. Display the prime factorization
3. Request a secret key as `n` integers (exponents for each lᵢ-isogeny)
4. Compute and display the corresponding public key
5. Optionally generate a visualization of the CSIDH graph for small primes 

## Example 

Interactive session with `p = 659`:
![Interactive session p=659](images/example_659.png)

![CSIDH Graph p=659](images/graph_659.png)


## Project Structure 

* main.py: Entry point for key generation and the interactive walk
* montgomery_elliptic_curves.py Montgomery curve arithmetic and finding points of order l_i
* isogenies.py: Core isogeny logic using Velu's formulas
* csidh_primes: Finds valid CSIDH primes with n specified
* csidh_graph.py: Graph visualization
* keys.py: Secret key input handling

## License
This project is licensed under the MIT License. Feel free to use it for learning and research. 

## References
[CH17]: C. Costello and H. Hisil "A simple and compact algorithm for SIDH with arbitrary degree isogenies" (2017)

