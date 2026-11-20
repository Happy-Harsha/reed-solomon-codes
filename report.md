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


### Task 2.

We assume that for all $w' \in \mathbb K^n, w' \not = w, \Delta(y, c(w)) < \Delta(y, c(w'))$.  
For all vector $v \in \mathbb K^n$, let $P_v$ the polynomial associated with $v$.  

We start by searching the bounds of $\Delta(c(w), c(w'))$.
$w$ and $w'$ are different. So, $P_w - P_{w}' = P_{w - w'}$ is a non-null polynom of degree at most $n - 1$.  
So, P_{w - w'} has at most $n - 1$ roots.    
So, $\Delta(c(w), c(w')) \geq N - (n - 1) = N - n + 1$.

We search the maximal $\Delta(c(w), y)$ such that $c(w)$ remains the unique closest codeword to $y$.  
By triangular inequality, we have $\Delta(c(w'), y) + \Delta(y, c(w)) \geq \Delta(c(w), c(w'))$.  
By rearrenging the above inequality, we get  
$\Delta(c(w'), y) \geq \Delta(c(w), c(w')) - \Delta(y, c(w)) \geq N - n + 1 - \Delta(y, c(w))$.   
But we also have $\Delta(y, c(w)) < \Delta(y, c(w'))$  
A sufficient condition is therefore $\Delta(c(w), y) < N - n + 1 - \Delta(y, c(w))$  
And finally $2 \Delta(c(w), y) < N - n + 1$  


The maximal error that Solomon's codes can handle is $\lfloor \frac {N - n} 2 \rfloor$. 

