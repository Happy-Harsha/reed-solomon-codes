#ifndef LINEAR_SOLVING_H
#define LINEAR_SOLVING_H


#include "Matrix_ff.h"
#include "Word.h"


/* 
Solve the linear system Mx = b
We then create A = (M | b)
M must be triangular.

The result is x if it exists, as a column matrix. 
If it doesn't exists, the result is a matrix of size 0, 0 and with null pointer for the data.
If there are infinite possible x, it gives one solution.

Be aware, this function modify the matrix !!
*/
struct MatrixFF triangular_linear_solving_M(struct MatrixFF A, uint32_t p);



/* 
Solve the linear system Mx = b
M must be triangular.

The result is x if it exists. 
If it doesn't exists, the result is an empty word with null pointer for the data and with a size of 0.
If there are infinite possible x, it gives one solution.
*/
struct Word triangular_linear_solving_W(struct MatrixFF M, struct Word b, uint32_t p);



/* 
Solve the linear system Mx = b
We then create A = (M | b)

The result is x if it exists. 
If it doesn't exists, the result is a matrix of size 0, 0 and with null pointer for the data.
If there are infinite possible x, it gives one solution.

Be aware, this function modify the matrix !!
*/
struct MatrixFF gaussian_elimination_M(struct MatrixFF A, uint32_t p);


/* 
Solve the linear system Mx = b

The result is x if it exists. 
If it doesn't exists, the result is a matrix of size 0, 0 and with null pointer for the data.
If there are infinite possible x, it gives one solution.

Be aware, this function modify the matrix !!
*/
struct Word gaussian_elimination(struct MatrixFF M, struct Word b, uint32_t p);


/*
Find the decomposition M = LU
With L a lower triangular matrix, and U an upper triangular matrix.

L and U are out parameters, be aware that this function doesn't free the memory of previous L and U.
*/
void LU_decomposition(struct MatrixFF M, struct MatrixFF* L, struct MatrixFF* U, uint32_t p);


#endif
