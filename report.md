## Report

This file contains :
- The answers of theorical tasks
- Reflexions about complexity / choice making / ...

### Task 1.1

For this section, we will define $n$ as the number of interpolation points, and $p$ as the degree of the polynomial $w$.  
We came up with multiple algorithms for polynomial evaluation :

The first one (called **codeword** into the code) come from the fact that   
$w_0 + w_1 x + w_2 x^2 + ... + w_n x^n = w_0 + x (w_1 + x (w_2 + ...))$  
So, the complexity of an evaluation is linear in $p$.  
The complexity of all the evaluations is $C = \theta(np)$.

The second one (called **codeword_v2** in the code) come from the FFT part of the course notes.   
Let $f(p, n)$ be the complexity of the algorithm for $n$ interpolation points and a polynomial of degree $p$.  
Then, $f(p, n) = \theta(p + n) + 2 * f(p/2, n)$.  
We consider in this formula that Pe has the same size of Po, it doesn't change the complexity for a huge $p$ and a huge $n$.  
Then, we can consider the different recursive calls as a tree.  

+ $f(p, n)$
    + $f(p/2, n)$
        + $f(p/4, n)$
            + ...
        + $f(p/4, n)$
            + ...
    + $f(p/2, n)$
        + $f(p/4, n)$
            + ...
        + $f(p/4, n)$
            + ...

Each call adds $p+n$ to the complexity.  
At the first layer, we have $p + n$ that is added.  
In the second layer, we have $p + 2n$ that is added.  
In the third layer, we have $p + 4n$.  
So, for the $i$-th layer, $p + 2^in$ is added.  
$C = \theta(\sum_{i=0} ^{log_2(p)} p + 2^i n) = \theta(log_2(p)p + 2^{log_2(p)}n) = \theta(log_2(p)p + np) = \theta(np)$  
But, the computation of codeword_v2 needs a lot of malloc and free operations, which slow down a lot the program.  
So, we will use the first version than the second one.