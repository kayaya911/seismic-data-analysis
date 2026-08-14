// stricter parsing and error handling
"use strict";





//-------------------------------------------------------------------------------------------------
function CreateSymmetricMatrix(n, real = true) {
    // Create a random symmetric (real) or Hermitian (complex) matrix
    //
    // Parameters:
    //   n    : Matrix size (n×n)
    //   real : true for real symmetric, false for complex Hermitian (default: true)
    //
    // Returns:
    //   n×n symmetric (real) or Hermitian (complex) matrix
    //   Random values in range [-1, 1]
    //
    // Properties:
    //   - Symmetric: A[i,j] = A[j,i] (for real)
    //   - Hermitian: A[i,j] = conj(A[j,i]) (for complex)
    //   - Diagonal elements are always real
    //
    // Examples:
    //   CreateSymmetricMatrix(3)        → 3×3 real symmetric
    //   CreateSymmetricMatrix(4, true)  → 4×4 real symmetric
    //   CreateSymmetricMatrix(5, false) → 5×5 complex Hermitian
    //
    // Author   : Dr. Yavuz Kaya, P.Eng.
    // Modified : 16.Feb.2026

    // INPUT VALIDATION
    if (!Number.isInteger(n) || n <= 0) { throw new Error('CreateSymmetricMatrix: n must be a positive integer'); }
    
    if (typeof real !== 'boolean') { throw new Error('CreateSymmetricMatrix: real must be true or false'); }
    
    // HELPER: Random value in [-1, 1]
    function randomValue() { return 2 * Math.random() - 1; }
    
    // CREATE MATRIX
    const A = new Array(n);
    for (let i = 0; i < n; i++) {
        A[i] = new Array(n);
    }
    
    // FILL MATRIX
    if (real) {
        // REAL SYMMETRIC MATRIX
        
        // Fill upper triangle (including diagonal)
        for (let i = 0; i < n; i++) {
            for (let j = i; j < n; j++) {
                A[i][j] = randomValue();
            }
        }
        
        // Mirror to lower triangle: A[j,i] = A[i,j]
        for (let i = 0; i < n; i++) {
            for (let j = 0; j < i; j++) {
                A[i][j] = A[j][i];
            }
        }
    } else {
        // COMPLEX HERMITIAN MATRIX
        
        // Fill upper triangle (including diagonal)
        for (let i = 0; i < n; i++) {
            for (let j = i; j < n; j++) {
                if (i === j) {
                    // Diagonal: real values only
                    A[i][j] = new ComplexNum(randomValue(), 0);
                } else {
                    // Off-diagonal: complex values
                    A[i][j] = new ComplexNum(randomValue(), randomValue());
                }
            }
        }
        
        // Mirror to lower triangle: A[j,i] = conj(A[i,j])
        for (let i = 0; i < n; i++) {
            for (let j = 0; j < i; j++) {
                A[i][j] = Conj(A[j][i]);
            }
        }
    }
    
    return A;
}
//-------------------------------------------------------------------------------------------------
function randomBoolean() { return Math.random() < 0.5; }
//-------------------------------------------------------------------------------------------------
function QR_Test() {

    let maxErr, err1, err2, Ver1, Ver2, Ver3, qrRes, hesRes, isReal, isTridiagonal, isSymmHermi, ecoSize, A=[];
    let isUT, Flag, Options;
    let sum1=0, sum2=0, sum3=0, sum4=0, sum5=0, sum6=0, sum7=0, sum8=0;
    let startTime, totalTime=0, mSize = 15, tol=1e-12;
    let NumSim = 1000;

    for (let rr=0; rr<NumSim; rr++) {

        console.log(rr)
        isReal        = randomBoolean();
        isTridiagonal = randomBoolean();
        isSymmHermi   = randomBoolean();
        ecoSize       = randomBoolean();

        A         = CreateSymmetricMatrix(mSize, isReal);  
        startTime = performance.now();
        if (isReal) {
            // Real-Valued Matrix
            if (isSymmHermi) { 

                if (isTridiagonal) {
                    
                    hesRes = Hess(Copy(A),  {structure: 'symmetric', checkMatrix: false, tol:1e-10 } );

                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:isTridiagonal, ecoSize:false, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(hesRes.H); } else {  qrRes  = QR(hesRes.H, Options); }
                   
                    
                    // Validation
                    Ver1   = Subtract(hesRes.H,  Multiply(qrRes.Q, qrRes.R));                       // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));  // Norm( Q'xQ - I )   < 1e-10
                    Ver3   = det(qrRes.Q);                                                          // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                     // R is upper triangular (all below-diagonal entries ≈ 0)
                    Flag   = 'QR_real_symmetric_tridiagonal';

                    qrRes.A     = hesRes.H;
                    qrRes.Flag  = Flag;
                    sum1++;
                    
                }
                else {

                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:isTridiagonal, ecoSize:false, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(A); } else {  qrRes  = QR(A, Options); }

                    // Validation
                    Ver1   = Subtract(A,  Multiply(qrRes.Q, qrRes.R));                                // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));    // Norm( Q'xQ - I )   < 1e-10
                    Ver3   = det(qrRes.Q);                                                            // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                       // R is upper triangular (all below-diagonal entries ≈ 0)
                    Flag   = 'QR_real_symmetric';
                    
                    qrRes.A     = A;
                    qrRes.Flag  = Flag;
                    sum2++;
                }
            
            } 
            else {
                
                A[2][0] = 10.54;  // non-symmetric 

                if (ecoSize) {

                    if (randomBoolean()) { 
                        // tall rectangular matrix  (add two rows)
                        A.push(Rand(mSize)); A.push(Rand(mSize));
                        Flag   = 'QR_real_eco_tall';
                    } else { 
                        // wide rectangular matrix
                        for (let i = 0; i < A.length; i++) { A[i].push(Math.random(), Math.random());}
                        Flag   = 'QR_real_full';
                    } 
                    
                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:false, ecoSize:ecoSize, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(A); } else {  qrRes  = QR(A, Options); }
                   
                    // Validation
                    Ver1   = Subtract(A,  Multiply(qrRes.Q, qrRes.R));                               // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));   // Norm( Q'xQ - I )   < 1e-10
                    if (qrRes.Q.length != qrRes.Q[0].length) {Ver3 = 1; } else { Ver3   = det(qrRes.Q); } // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                      // R is upper triangular (all below-diagonal entries ≈ 0)

                    qrRes.A     = A;
                    qrRes.Flag  = Flag;
                    sum3++;
                }
                else {

                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:false, ecoSize:ecoSize, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(A); } else {  qrRes  = QR(A, Options); }

                    // Validation
                    Ver1   = Subtract(A,  Multiply(qrRes.Q, qrRes.R));                               // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));   // Norm( Q'xQ - I )   < 1e-10
                    Ver3   = det(qrRes.Q);                                                           // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                      // R is upper triangular (all below-diagonal entries ≈ 0)
                    Flag   = 'QR_real_full';
                    
                    qrRes.A     = A;
                    qrRes.Flag  = Flag;
                    sum4++;
                }

            }
        } else {

            // Complex-Valued Matrix
            if (isSymmHermi) {

                if (isTridiagonal) {

                    hesRes = Hess(Copy(A),  {structure: 'hermitian', checkMatrix: false, tol:1e-10 } );
                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:isTridiagonal, ecoSize:false, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(hesRes.H); } else {  qrRes  = QR(hesRes.H, Options); }

                    // Validation
                    Ver1   = Subtract(hesRes.H,  Multiply(qrRes.Q, qrRes.R));                       // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));  // Norm( Q'xQ - I )   < 1e-10
                    Ver3   = det(qrRes.Q);                                                          // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                     // R is upper triangular (all below-diagonal entries ≈ 0)
                    Flag   = 'QR_complex_hermitian_tridiagonal';
                    sum5++;
                }
                else {
                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:isTridiagonal, ecoSize:false, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(A); } else {  qrRes  = QR(A, Options); }
                    
                    // Validation
                    Ver1   = Subtract(A,  Multiply(qrRes.Q, qrRes.R));                              // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));  // Norm( Q'xQ - I )   < 1e-10
                    Ver3   = det(qrRes.Q);                                                          // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                     // R is upper triangular (all below-diagonal entries ≈ 0)
                    Flag   = 'QR_complex_hermitian';

                    qrRes.A     = A;
                    qrRes.Flag  = Flag;
                    sum6++;
                }
                
            } 
            else {
                
                A[2][0] = new ComplexNum(10.54, 8.98);  // non-symmetric 

                if (ecoSize) {

                    if (randomBoolean()) { 
                        // tall rectangular matrix  (add two rows)
                        A.push(Rand_Complex(mSize)); A.push(Rand_Complex(mSize));
                        Flag   = 'QR_complex_eco_tall';
                    } else { 
                        // wide rectangular matrix
                        for (let i = 0; i < A.length; i++) { A[i].push(Rand_Complex(1)[0], Rand_Complex(1)[0]); }  
                        Flag   = 'QR_complex_full';
                    }
                    
                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:false, ecoSize:ecoSize, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(A); } else {  qrRes  = QR(A, Options); }

                    // Validation
                    Ver1   = Subtract(A,  Multiply(qrRes.Q, qrRes.R));                               // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));   // Norm( Q'xQ - I )   < 1e-10
                    if (qrRes.Q.length != qrRes.Q[0].length) {Ver3 = 1; } else { Ver3   = det(qrRes.Q); } // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                      // R is upper triangular (all below-diagonal entries ≈ 0)

                    qrRes.A     = A;
                    qrRes.Flag  = Flag;
                    sum7++;

                }
                else {

                    Options = { auto:false, isReal: isReal, isSymmHermi: isSymmHermi, isTridiagonal:false, ecoSize:ecoSize, tol:tol};
                    if (randomBoolean()) { qrRes  = QR(A); } else {  qrRes  = QR(A, Options); }

                    // Validation
                    Ver1   = Subtract(A,  Multiply(qrRes.Q, qrRes.R));                               // Norm( A - QxR  )   < 1e-10
                    Ver2   = Subtract(Multiply(Transpose(qrRes.Q), qrRes.Q), Eye(qrRes.Q.length));   // Norm( Q'xQ - I )   < 1e-10
                    Ver3   = det(qrRes.Q);                                                           // Abs ( qrRes.Q  )   == 1.0
                    isUT   = isUpperTriangular(qrRes.R, 1e-10);                                      // R is upper triangular (all below-diagonal entries ≈ 0)
                    Flag   = 'QR_complex_full';

                    qrRes.A     = A;
                    qrRes.Flag  = Flag;
                    sum8++;
                }
                
            } 
        }
        totalTime += (performance.now() - startTime);

        
        // QR results
        console.log(qrRes)
        console.log(Flag)
        console.log('maxErr : ' + maxErr );
        
        // Error calculation
        err1   = Norm(Ver1, 'fro');
        err2   = Norm(Ver2, 'fro');
        maxErr = Math.max(err1, err2);

        // Check error     
        if ((maxErr > 1e-10 || !isUT || (Abs(Ver3)-1 > 1e-10) )) {

            //Print(A, !isReal)
            console.log(Flag)
            console.log('maxErr : ' + maxErr );

            break;
        }
        console.log('-------------------------------------------------------------------')
    
    }

    console.log('-------------------------------------------------------------------')
    console.log('---                    SUMMARY                                  ---')
    console.log('-------------------------------------------------------------------')
    console.log('Real-----Symmetric (Square)----------Tridiagonal--(sum1)  : ' + sum1);
    console.log('Real-----Symmetric (Square)-----------------------(sum2)  : ' + sum2);
    console.log('Real-----NonSymmetric (Rectangular)--EconomySize--(sum3)  : ' + sum3);
    console.log('Real-----NonSymmetric (Rectangular)---------------(sum4)  : ' + sum4);

    console.log('Complex--Hermitian (Square)----------Tridiagonal--(sum5)  : ' + sum5);
    console.log('Complex--Hermitian (Square)-----------------------(sum6)  : ' + sum6);
    console.log('Complex--NonHermitian (Rectangular)--EconomySize--(sum7)  : ' + sum7);
    console.log('Complex--NonHermitian (Rectangular)---------------(sum8)  : ' + sum8);

    console.log('---------------------------------------------------Total  : ' + (sum1+sum2+sum3+sum4+sum5+sum6+sum7+sum8).toString())
    console.log('Average Time (ms) : ' + (totalTime / NumSim).toPrecision(2))


    function isUpperTriangular(matrix, tol) {
        for (let i = 1; i < matrix.length; i++) {
            for (let j = 0; j < i; j++) {
                const val = (matrix[i][j] instanceof ComplexNum) ? Math.sqrt(matrix[i][j].Re**2 + matrix[i][j].Im**2) : Math.abs(matrix[i][j]);
                if (val > tol) return false;
            }
        }
        return true;
    }

}
//-------------------------------------------------------------------------------------------------
function Hess_Test() {
    let A=[], isReal, isSymmHermi, Hess_res, flag=false;
    let mSize = 37,   tol = 1e-10;
    let NumSim = 100;

    for (let rr=0; rr<NumSim; rr++) {

        isReal       = randomBoolean();
        isSymmHermi  = randomBoolean();
        A            = CreateSymmetricMatrix(mSize, isReal); 

        if (isReal) {
            // Real-Valued Matrix
            if (isSymmHermi) {
                // Real-Valued-Symmetric
                Hess_res = Hess(A, {auto: false,   isReal:isReal,   isSymmHermi:isSymmHermi,   tol:1e-14});
            }
            else {
                // Real-Valued-NonSymmetric
                A[2][0] = 10.5445;  // non-symmetric
                A[3][0] = 897.533;
                Hess_res = Hess(A, {auto: false,   isReal:isReal,   isSymmHermi:isSymmHermi,   tol:1e-14});
            }
        } else {
            // Complex-Valued Matrix
            if (isSymmHermi) {
                // Complex-Valued-Hermetian
                Hess_res = Hess(A, {auto: false,   isReal:isReal,   isSymmHermi:isSymmHermi,   tol:1e-14});
            }
            else {
                // Complex-Valued-NonHermetian
                A[2][0] = new ComplexNum(10.54, 8.98);  // non-symmetric 
                A[3][0] = new ComplexNum(879, 898);
                Hess_res = Hess(A, {auto: false,   isReal:isReal,   isSymmHermi:isSymmHermi,   tol:1e-14});
            }
        }

        // Verify the results
        let t1 = Multiply(Transpose(Hess_res.Q), Hess_res.Q);                       // I = Q^T * Q
        let t2 = Multiply(Multiply(Hess_res.Q, Hess_res.H), Transpose(Hess_res.Q))  // A = Q * H * Q^T
        let t3 = Norm(Subtract(t2, A),           'fro');                            //  ||Q*H*Q^H - A||_F
        let t4 = Norm(Subtract(t1, Eye(mSize)),  'fro');                            // ||Q^H*Q - I||_F

        if (t3 > tol  ) {  flag = true;  }
        if (t4 > tol  ) {  flag = true;  }

        console.log('Iteration Number   : ' + rr)
        if (flag) {
            console.log('Iteration Number      : ' + rr)
            console.log('IsReal                : ' + isReal)
            console.log('isSymmHermi           : ' + isSymmHermi)
            console.log('I = Q^T * Q      err  : ' + t4)
            console.log('A = Q * H * Q^T  err  : ' + t3)
            return
        }
    }
    return "ASD"
}
//-------------------------------------------------------------------------------------------------
function det(A) {
    const n = A.length;

    // Validate square matrix
    if (A.some(row => row.length !== n)) {
        throw new Error("Matrix must be square");
    }

    // Normalize entries: wrap plain numbers as ComplexNum
    const toC = v => (v instanceof ComplexNum) ? v : new ComplexNum(v, 0);

    // Work on a deep copy so we don't mutate the original
    let M = A.map(row => row.map(toC));

    // LU decomposition with partial pivoting (Gaussian elimination)
    // Track sign flips from row swaps
    let sign = new ComplexNum(1, 0);

    for (let col = 0; col < n; col++) {

        // --- Partial pivoting: find row with largest |pivot| at or below current row ---
        let maxAbs = -1, pivotRow = -1;
        for (let row = col; row < n; row++) {
            const a = M[row][col].Abs();
            if (a > maxAbs) { maxAbs = a; pivotRow = row; }
        }

        // Singular matrix
        if (maxAbs === 0) return new ComplexNum(0, 0);

        // Swap rows if needed
        if (pivotRow !== col) {
            [M[col], M[pivotRow]] = [M[pivotRow], M[col]];
            sign = sign.Multiply(-1);   // each swap flips the sign of det
        }

        const pivot = M[col][col];

        // Eliminate entries below the pivot
        for (let row = col + 1; row < n; row++) {
            const factor = M[row][col].Divide(pivot);
            for (let k = col; k < n; k++) {
                M[row][k] = M[row][k].Subtract(factor.Multiply(M[col][k]));
            }
        }
    }

    // det = sign * product of diagonal entries (upper triangular after elimination)
    let result = sign;
    for (let i = 0; i < n; i++) {
        result = result.Multiply(M[i][i]);
    }

    return result; // ComplexNum
}
//-------------------------------------------------------------------------------------------------


function Verify_Eig(A, eigenvalues, eigenvectors, tol) {
    let D = eigenvalues;
    let V = Transpose(eigenvectors, {conjugate: false});
    let M1 = Multiply(A, V);
    let M2 = Multiply(V, Diag(D));
    let Diff = Subtract(M1, M2);
    let nEig = eigenvalues.length;
    let residual = new Array(nEig);
    let pass     = new Array(nEig);
    let allPass  = true;
    
    // Compute ||A||_F once for size-independent relative residual
    const normA = Norm(A, 'fro');
    
    for (let i = 0; i < nEig; i++) {
        let col = Diff.map(row => row[i]);
        residual[i] = Norm(col, 'fro') / normA;  // relative to matrix norm
        pass[i]     = residual[i] < tol;
        if (!pass[i]) { allPass = false; }
    }
    return {
        matrix       : A,
        pass         : allPass,
        eigenvalues  : D,
        residual     : residual,
        perEigenPass : pass
    };
}



function Eig_Test()
{
    /*
     * Randomized verification of Eig() for:
     *
     *   1. Real symmetric tridiagonal
     *   2. Real symmetric positive definite
     *   3. Real symmetric
     *   4. Real general
     *   5. Complex Hermitian tridiagonal
     *   6. Complex Hermitian positive definite
     *   7. Complex Hermitian
     *   8. Complex general
     *
     * The principal verification is the relative eigenpair residual:
     *
     *   ||A*v - lambda*v||_2 / ||A||_F
     */

    const numberOfSimulations = 5000;

    const minimumSize = 5;
    const maximumSize = 20;

    const solverTolerance = 1e-14;
    const verificationTolerance = 1e-10;

    const categoryCounts = {
        realSymmetricTridiagonal       : 0,
        realSymmetricPositiveDefinite  : 0,
        realSymmetric                  : 0,
        realGeneral                    : 0,
        complexHermitianTridiagonal    : 0,
        complexHermitianPositiveDefinite: 0,
        complexHermitian               : 0,
        complexGeneral                 : 0
    };

    let numberPassed = 0;
    let numberFailed = 0;

    const failures = [];

    for (
        let simulationIndex = 0;
        simulationIndex < numberOfSimulations;
        simulationIndex++
    )
    {
        // ---------------------------------------------------------
        // Select matrix size and matrix class.
        // ---------------------------------------------------------

        const matrixSize =
            Math.floor(
                Math.random() *
                (maximumSize - minimumSize + 1)
            ) +
            minimumSize;

        const isReal = randomBoolean();
        const isSymmHermi = randomBoolean();

        /*
         * Positive definiteness is meaningful here only for a
         * symmetric or Hermitian matrix.
         */
        const isPosDef =
            isSymmHermi &&
            randomBoolean();

        /*
         * General nonsymmetric matrices should not be labelled as
         * symmetric/Hermitian tridiagonal solver cases.
         */
        const isTridiagonal =
            isSymmHermi &&
            randomBoolean();

        // ---------------------------------------------------------
        // Generate the base matrix.
        // ---------------------------------------------------------

        const B = isReal
            ? Create_Real_Matrix(matrixSize)
            : Create_Complex_Matrix(matrixSize);

        let A;
        let label;

        // ---------------------------------------------------------
        // Construct the requested matrix class.
        // ---------------------------------------------------------

        if (isSymmHermi)
        {
            A = isPosDef
                ? MakePosDef(B)
                : MakeSymmetric(B);

            if (isTridiagonal)
            {
                const hessResult = Hess(
                    A,
                    {
                        auto        : false,
                        isReal      : isReal,
                        isSymmHermi : true,
                        tol         : solverTolerance
                    }
                );

                A = hessResult.H;

                if (isReal)
                {
                    categoryCounts
                        .realSymmetricTridiagonal++;

                    label =
                        "Real | Symmetric | Tridiagonal";
                }
                else
                {
                    categoryCounts
                        .complexHermitianTridiagonal++;

                    label =
                        "Complex | Hermitian | Tridiagonal";
                }
            }
            else if (isPosDef)
            {
                if (isReal)
                {
                    categoryCounts
                        .realSymmetricPositiveDefinite++;

                    label =
                        "Real | Symmetric | Positive definite";
                }
                else
                {
                    categoryCounts
                        .complexHermitianPositiveDefinite++;

                    label =
                        "Complex | Hermitian | Positive definite";
                }
            }
            else
            {
                if (isReal)
                {
                    categoryCounts.realSymmetric++;

                    label =
                        "Real | Symmetric";
                }
                else
                {
                    categoryCounts.complexHermitian++;

                    label =
                        "Complex | Hermitian";
                }
            }
        }
        else
        {
            A = B;

            if (isReal)
            {
                categoryCounts.realGeneral++;
                label = "Real | General";
            }
            else
            {
                categoryCounts.complexGeneral++;
                label = "Complex | General";
            }
        }

        // ---------------------------------------------------------
        // Compute all eigenpairs.
        // ---------------------------------------------------------

        let result;

        try
        {
            result = Eig(
                A,
                {
                    auto          : false,
                    isReal        : isReal,
                    isSymmHermi   : isSymmHermi,
                    isPosDef      : isPosDef,
                    isTridiagonal : isTridiagonal,
                    tol           : solverTolerance
                }
            );
        }
        catch (error)
        {
            numberFailed++;

            failures.push({
                simulation : simulationIndex,
                matrixSize : matrixSize,
                label      : label,
                reason     : "Eig threw an exception",
                error      : error.message,
                matrix     : A
            });

            console.error(
                "Eig_Test failed at simulation " +
                simulationIndex +
                ": " +
                error.message
            );

            break;
        }

        // ---------------------------------------------------------
        // Validate the returned structure.
        // ---------------------------------------------------------

        if (
            result == null ||
            !Array.isArray(result.eigenvalues) ||
            !Array.isArray(result.eigenvectors)
        )
        {
            numberFailed++;

            failures.push({
                simulation : simulationIndex,
                matrixSize : matrixSize,
                label      : label,
                reason     : "Incomplete eigensolver result",
                matrix     : A,
                result     : result
            });

            break;
        }

        if (
            result.eigenvalues.length !== matrixSize ||
            result.eigenvectors.length !== matrixSize
        )
        {
            numberFailed++;

            failures.push({
                simulation       : simulationIndex,
                matrixSize       : matrixSize,
                label            : label,
                reason           : "Incorrect number of eigenpairs",
                numberOfValues   : result.eigenvalues.length,
                numberOfVectors  : result.eigenvectors.length,
                matrix           : A,
                result           : result
            });

            break;
        }

        let vectorDimensionsAreValid = true;

        for (let k = 0; k < matrixSize; k++)
        {
            if (
                !Array.isArray(result.eigenvectors[k]) ||
                result.eigenvectors[k].length !== matrixSize
            )
            {
                vectorDimensionsAreValid = false;
                break;
            }
        }

        if (!vectorDimensionsAreValid)
        {
            numberFailed++;

            failures.push({
                simulation : simulationIndex,
                matrixSize : matrixSize,
                label      : label,
                reason     : "Invalid eigenvector dimensions",
                matrix     : A,
                result     : result
            });

            break;
        }

        // ---------------------------------------------------------
        // Verify A*v_k = lambda_k*v_k.
        // ---------------------------------------------------------

        const verification = Verify_Eig(
            A,
            result.eigenvalues,
            result.eigenvectors,
            verificationTolerance
        );

        if (!verification.pass)
        {
            numberFailed++;

            let maximumResidual = 0.0;
            let failedEigenpair = -1;

            for (
                let k = 0;
                k < verification.residual.length;
                k++
            )
            {
                if (
                    verification.residual[k] >
                    maximumResidual
                )
                {
                    maximumResidual =
                        verification.residual[k];

                    failedEigenpair = k;
                }
            }

            failures.push({
                simulation      : simulationIndex,
                matrixSize      : matrixSize,
                label           : label,
                failedEigenpair : failedEigenpair,
                maximumResidual : maximumResidual,
                residuals       : verification.residual,
                matrix          : A,
                result          : result
            });

            console.error(
                "Eig_Test failure\n" +
                "Simulation       : " + simulationIndex + "\n" +
                "Matrix size      : " + matrixSize + "\n" +
                "Matrix class     : " + label + "\n" +
                "Failed eigenpair : " + failedEigenpair + "\n" +
                "Maximum residual : " + maximumResidual
            );

            /*
             * Stop at the first failure so that its matrix remains
             * easy to inspect and reproduce.
             */
            break;
        }

        numberPassed++;

        console.log(
            "Simulation " +
            simulationIndex +
            " passed | " +
            label
        );
    }

    const summary = {
        passed         : numberFailed === 0,
        numberPassed   : numberPassed,
        numberFailed   : numberFailed,
        categoryCounts : categoryCounts,
        failures       : failures
    };

    console.log("--------------------------------------------");
    console.log("Eig_Test summary");
    console.log("--------------------------------------------");
    console.log("Passed : " + numberPassed);
    console.log("Failed : " + numberFailed);
    console.log(categoryCounts);

    if (failures.length > 0)
    {
        console.log("First failure:");
        console.log(failures[0]);
    }

    return summary;

    // =============================================================
    // Local matrix-generation helpers
    // =============================================================

    function Create_Real_Matrix(size)
    {
        return Array.from(
            { length: size },
            () => Array.from(
                { length: size },
                () => 2.0 * Math.random() - 1.0
            )
        );
    }

    function Create_Complex_Matrix(size)
    {
        return Array.from(
            { length: size },
            () => Array.from(
                { length: size },
                () => new ComplexNum(
                    2.0 * Math.random() - 1.0,
                    2.0 * Math.random() - 1.0
                )
            )
        );
    }

    function MakeSymmetric(matrix)
    {
        /*
         * For complex matrices, Transpose must produce the conjugate
         * transpose for this to construct a Hermitian matrix.
         */
        return Multiply(
            Add(Transpose(matrix), matrix),
            0.5
        );
    }

    function MakePosDef(matrix)
    {
        /*
         * Constructs A = B^H*B.
         *
         * For a full-rank square B, A is Hermitian positive definite.
         * If B is rank deficient, A is only positive semidefinite.
         */
        return Multiply(
            Transpose(matrix),
            matrix
        );
    }
}


//-------------------------------------------------------------------------------------------------
function Eig(A, Option) {

    // Computes the eigenvalues and eigenvectors of a square matrix A.
    // Automatically detects matrix properties (real/complex, symmetric/Hermitian,
    // positive definite, tridiagonal) and dispatches to the appropriate helper.
    //
    // Parameters:
    //   A      : 2D array — square matrix (real or complex-valued)
    //   Option : options object (optional)
    //     {
    //       auto          : boolean  →  true  = auto-detect all matrix properties [default: true]
    //                                   false = use caller-supplied flags below (no re-validation)
    //       isReal        : boolean  →  true  = all elements are real-valued
    //                                   false = matrix contains ComplexNum elements
    //       isSymmHermi   : boolean  →  true  = symmetric (real) or Hermitian (complex)
    //       isPosDef      : boolean  →  true  = symmetric/Hermitian and positive definite
    //       isTridiagonal : boolean  →  true  = matrix is tridiagonal
    //       tol           : number   →  numerical zero threshold  [default: 1e-14]
    //     }
    //
    // Returns:  { eigenvalues, eigenvectors }
    //   eigenvalues  : 1D array of eigenvalues (real numbers or ComplexNum objects), length n
    //   eigenvectors : 2D array whose columns are the corresponding eigenvectors, width n
    //
    // All n eigenpairs are always computed and returned in the natural order produced by
    // the underlying helper. No sorting is applied.
    //
    // Dispatch hierarchy (evaluated in order, first match wins):
    //   n === 1                        → EigScalar                      (trivial)
    //   n === 2                        → Eig2x2                         (closed-form)
    //   isReal
    //     isSymmHermi && isTridiagonal → Eig_Real_Symm_Tridiag          (direct QR on tridiagonal)
    //     isSymmHermi && isPosDef      → Eig_Real_Symm_PosDef           (Cholesky-based)
    //     isSymmHermi                  → Eig_Real_Symm                  (Hess → tridiagonal → QR)
    //                                  → Eig_Real_General               (Hess → Francis double-shift QR)
    //   isComplex
    //     isSymmHermi && isTridiagonal → Eig_Complex_Hermitian_Tridiag  (direct QR on tridiagonal)
    //     isSymmHermi && isPosDef      → Eig_Complex_Hermitian_PosDef   (Cholesky-based)
    //     isSymmHermi                  → Eig_Complex_Hermitian          (Hess → tridiagonal → QR)
    //                                  → Eig_Complex_General            (Hess → single-shift complex QR)
    //
    // Examples:
    //   Eig([[2, 1], [1, 2]])                               → { eigenvalues: [...], eigenvectors: [[...], [...]] }
    //   Eig(A, { auto: false, isReal: true, isSymmHermi: true, isPosDef: false, isTridiagonal: false })
    //       → routes directly to the real-symmetric helper and returns all eigenpairs
    //
    // Author   : Dr. Yavuz Kaya, P.Eng.
    // Modified : 15.Jun.2026

    // -------------------------------------------------------------------------
    // Step 1 — Apply defaults if Option is omitted
    // -------------------------------------------------------------------------
    if (Option == null) { return Eig(A, { auto: true, tol: 1e-14 }); }

    // -------------------------------------------------------------------------
    // Step 2 — Validate Option type
    // -------------------------------------------------------------------------
    if (typeof Option !== 'object' || Array.isArray(Option)) { throw new TypeError('Eig: Option must be a plain object.'); }

    // -------------------------------------------------------------------------
    // Step 3 — Validate input matrix
    // -------------------------------------------------------------------------
    if (!Array.isArray(A) || !Array.isArray(A[0])) { throw new Error('Eig: A must be a 2D array.');      }
    if (A.length !== A[0].length)                  { throw new Error('Eig: A must be a square matrix.'); }

    // -------------------------------------------------------------------------
    // Step 4 — Resolve options
    // -------------------------------------------------------------------------
    const tol  = (Option.tol  != null) ? Option.tol  : 1e-14;
    const auto = (Option.auto != null) ? Option.auto : true;

    const n = A.length;

    let isReal, isSymmHermi, isPosDef, isTridiagonal;

    if (auto) {
        // Auto-detect all matrix properties
        isReal        = IsReal(A);
        isSymmHermi   = isReal ? IsSymmetric(A) : IsHermitian(A);
        isPosDef      = isSymmHermi && IsPosDef(A);
        isTridiagonal = IsTridiagonal(A, tol, !isReal);
    } else {
        // Trust caller-supplied flags — no re-validation
        isReal        = (Option.isReal        != null) ? Option.isReal        : IsReal(A);
        isSymmHermi   = (Option.isSymmHermi   != null) ? Option.isSymmHermi   : (isReal ? IsSymmetric(A) : IsHermitian(A));
        isPosDef      = (Option.isPosDef      != null) ? Option.isPosDef      : false;
        isTridiagonal = (Option.isTridiagonal != null) ? Option.isTridiagonal : false;
    }

    // -------------------------------------------------------------------------
    // Step 5 — Dispatch
    // -------------------------------------------------------------------------

    // Scalar (1×1)
    if (n === 1) { return EigScalar(A); }

    // 2×2 — closed-form solution (real or complex)
    if (n === 2) { return Eig2x2(A, isReal); }

    if (isReal) {

        
        if      (isSymmHermi && isTridiagonal) { return Eig_Real_Symm_Tridiag(A);  }  // Real-Symmetric-Tridiagonal
        else if (isSymmHermi && isPosDef)      { return Eig_Real_Symm_PosDef(A);   }  // Real-Symmetric_PositiveDefinite
        else if (isSymmHermi)                  { return Eig_Real_Symm_PosDef(A);   }  // Real symmetric ==> same as Real-Symmetric_PositiveDefinite
        else                                   { return Eig_Real_General(A, tol);  }  // Real General -- Algorithm already includes Hessenberg reduction 

    } else {

        if      (isSymmHermi && isTridiagonal) { return Eig_Complex_Hermitian_Tridiag(A); }
        else if (isSymmHermi && isPosDef)      { return Eig_Complex_Hermitian_PosDef(A);  }
        else if (isSymmHermi)                  { return Eig_Complex_Hermitian(A);  }
        else                                   { return Eig_Complex_General(A, tol);           }

    }

    // Each helper computes all eigenpairs and returns { eigenvalues, eigenvectors }
    // in the natural order produced by its algorithm (no sorting, no truncation).
    
    function Eig_Real_Symm_Tridiag(A) {

        const n = A.length;
        const eps = Number.EPSILON;

        const d = new Array(n);
        const e = new Array(n);

        for (let i = 0; i < n; i++) {
            d[i] = A[i][i];
            e[i] = i < n - 1 ? A[i][i + 1] : 0.0;
        }

        const Z = new Array(n);
        for (let i = 0; i < n; i++) {
            Z[i] = new Array(n).fill(0.0);
            Z[i][i] = 1.0;
        }

        const maxIter = 30 * n;

        for (let l = 0; l < n; l++) {
            let iter = 0;

            while (true) {

                let m = l;
                while (m < n - 1) {
                    const offDiagTest = Math.abs(d[m]) + Math.abs(d[m + 1]);
                    if (Math.abs(e[m]) <= eps * offDiagTest) break;
                    m++;
                }

                if (m === l) break;

                if (++iter > maxIter) {
                    throw new Error(
                        "Eig_Real_Symm_Tridiag: no convergence after "
                        + maxIter + " iterations (index " + l + ")"
                    );
                }

                let g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                let r = Math.hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? r : -r));

                let s = 1.0;
                let c = 1.0;
                let p = 0.0;
                let underflow = false;

                for (let i = m - 1; i >= l; i--) {
                    const f = s * e[i];
                    const b = c * e[i];
                    r = Math.hypot(f, g);
                    e[i + 1] = r;

                    if (r === 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        underflow = true;
                        break;
                    }

                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;

                    for (let k = 0; k < n; k++) {
                        const t      = Z[k][i + 1];
                        Z[k][i + 1]  = s * Z[k][i] + c * t;
                        Z[k][i]      = c * Z[k][i] - s * t;
                    }
                }

                if (!underflow) {
                    d[l] -= p;
                    e[l]  = g;
                    e[m]  = 0.0;
                }
            }
        }

        const eigenvalues  = new Array(n);
        const eigenvectors = new Array(n);

        for (let j = 0; j < n; j++) {
            eigenvalues[j] = d[j];

            const vec = new Array(n);
            for (let k = 0; k < n; k++) vec[k] = Z[k][j];
            eigenvectors[j] = vec;
        }

        return { eigenvalues, eigenvectors };
    }
    
    function Eig_Real_Symm_PosDef(A) {

        const n   = A.length;
        const eps = Number.EPSILON;

        const H = [];
        for (let i = 0; i < n; i++) {
            H[i] = new Array(n);
            for (let j = 0; j < n; j++) H[i][j] = A[i][j];
        }

        const Q = [];
        for (let i = 0; i < n; i++) {
            Q[i] = new Array(n).fill(0.0);
            Q[i][i] = 1.0;
        }

        for (let k = 0; k < n - 2; k++) {

            const m = n - k - 1;

            const x = new Array(m);
            for (let i = 0; i < m; i++) x[i] = H[k + 1 + i][k];

            let xNorm = 0.0;
            for (let i = 0; i < m; i++) xNorm += x[i] * x[i];
            xNorm = Math.sqrt(xNorm);

            if (xNorm < eps) continue;

            const alpha = x[0] >= 0.0 ? -xNorm : xNorm;
            const v = x.slice();
            v[0] -= alpha;

            let vNorm = 0.0;
            for (let i = 0; i < m; i++) vNorm += v[i] * v[i];
            vNorm = Math.sqrt(vNorm);
            if (vNorm < eps) continue;
            for (let i = 0; i < m; i++) v[i] /= vNorm;

            for (let j = 0; j < n; j++) {
                let dot = 0.0;
                for (let i = 0; i < m; i++) dot += v[i] * H[k + 1 + i][j];
                dot *= 2.0;
                for (let i = 0; i < m; i++) H[k + 1 + i][j] -= dot * v[i];
            }

            for (let i = 0; i < n; i++) {
                let dot = 0.0;
                for (let j = 0; j < m; j++) dot += H[i][k + 1 + j] * v[j];
                dot *= 2.0;
                for (let j = 0; j < m; j++) H[i][k + 1 + j] -= dot * v[j];
            }

            for (let i = 0; i < n; i++) {
                let dot = 0.0;
                for (let j = 0; j < m; j++) dot += Q[i][k + 1 + j] * v[j];
                dot *= 2.0;
                for (let j = 0; j < m; j++) Q[i][k + 1 + j] -= dot * v[j];
            }
        }

        const d = new Array(n);
        const e = new Array(n);
        for (let i = 0; i < n; i++) {
            d[i] = H[i][i];
            e[i] = i < n - 1 ? H[i][i + 1] : 0.0;
        }

        const maxIter = 30 * n;

        for (let l = 0; l < n; l++) {
            let iter = 0;

            while (true) {

                let m = l;
                while (m < n - 1) {
                    const offDiag = Math.abs(d[m]) + Math.abs(d[m + 1]);
                    if (Math.abs(e[m]) <= eps * offDiag) break;
                    m++;
                }

                if (m === l) break;

                if (++iter > maxIter) {
                    throw new Error(
                        'Eig_Real_Symm_PosDef: no convergence after '
                        + maxIter + ' iterations (index ' + l + ')'
                    );
                }

                let g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                let r = Math.hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? r : -r));

                let s = 1.0;
                let c = 1.0;
                let p = 0.0;
                let underflow = false;

                for (let i = m - 1; i >= l; i--) {
                    const f = s * e[i];
                    const b = c * e[i];
                    r = Math.hypot(f, g);
                    e[i + 1] = r;

                    if (r === 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        underflow = true;
                        break;
                    }

                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;

                    for (let k = 0; k < n; k++) {
                        const t      = Q[k][i + 1];
                        Q[k][i + 1]  = s * Q[k][i] + c * t;
                        Q[k][i]      = c * Q[k][i] - s * t;
                    }
                }

                if (!underflow) {
                    d[l] -= p;
                    e[l]  = g;
                    e[m]  = 0.0;
                }
            }
        }

        const eigenvalues  = new Array(n);
        const eigenvectors = new Array(n);

        for (let j = 0; j < n; j++) {
            eigenvalues[j] = d[j];

            const vec = new Array(n);
            for (let k = 0; k < n; k++) vec[k] = Q[k][j];
            eigenvectors[j] = vec;
        }

        return { eigenvalues, eigenvectors };
    }    

    function Eig_Real_General(A, tol) {
        const n = A.length;
        
        const eps = (tol != null) ? tol : 1e-8;

        const epsDefl = Math.max(n * Number.EPSILON, 1e-14);

        const maxIterGlobal = 200 * n;

        const dat1 =  0.75;
        const dat2 = -0.4375;

        let H = A.map(row => row.slice());
        let Q = Array.from({length: n}, () => Array(n).fill(0));
        for (let i = 0; i < n; i++) Q[i][i] = 1.0;
        for (let k = 0; k < n - 2; k++) {
            const m = n - k - 1;
            const x = H.slice(k+1, k+1+m).map(r => r[k]);
            let xNorm = Math.sqrt(x.reduce((s,v)=>s+v*v,0));
            if (xNorm < eps) continue;
            const alpha = x[0] >= 0 ? -xNorm : xNorm;
            let v = x.slice();
            v[0] -= alpha;
            let vNorm = Math.sqrt(v.reduce((s,vi)=>s+vi*vi,0));
            if (vNorm < eps) continue;
            v = v.map(vi => vi / vNorm);
            for (let j = 0; j < n; j++) {
                let dot = v.reduce((s,vi,i) => s + vi * H[k+1+i][j], 0) * 2;
                for (let i = 0; i < m; i++) H[k+1+i][j] -= dot * v[i];
            }
            for (let i = 0; i < n; i++) {
                let dot = v.reduce((s,vj,j) => s + H[i][k+1+j] * vj, 0) * 2;
                for (let j = 0; j < m; j++) H[i][k+1+j] -= dot * v[j];
            }
            for (let i = 0; i < n; i++) {
                let dot = v.reduce((s,vj,j) => s + Q[i][k+1+j] * vj, 0) * 2;
                for (let j = 0; j < m; j++) Q[i][k+1+j] -= dot * v[j];
            }
        }

        let hNormF = 0;
        for (let ii = 0; ii < n; ii++) for (let jj = 0; jj < n; jj++) hNormF += H[ii][jj] * H[ii][jj];
        hNormF = Math.sqrt(hNormF);
        const subFloor = epsDefl * hNormF;
        let hi = n - 1;
        let totalIter = 0;

        let iterAtHi = 0;
        let prevHi   = -1;

        while (hi > 0 && totalIter < maxIterGlobal) {
            if (hi !== prevHi) {
                iterAtHi = 0;
                prevHi   = hi;
            }

            
            let lo = hi;
            
            while (lo > 0 && Math.abs(H[lo][lo-1]) > Math.max(epsDefl * (Math.abs(H[lo-1][lo-1]) + Math.abs(H[lo][lo])), subFloor)) {
                lo--;
            }

            if (lo === hi) {
                hi--;
                continue;
            }
            if (lo === hi - 1) {
                const trB   = H[lo][lo] + H[hi][hi];
                const dtB   = H[lo][lo] * H[hi][hi] - H[lo][hi] * H[hi][lo];
                const discB = trB * trB - 4 * dtB;
                if (discB < 0) {
                    hi -= 2;
                    continue;
                }
                {
                    const s2   = Math.sqrt(discB) / 2;
                    const lam1 = trB / 2 + s2;
                    const a = H[lo][lo], b = H[lo][hi], c = H[hi][lo], d = H[hi][hi];
                    let vx, vy;
                    if (Math.abs(b) >= Math.abs(c)) { vx = b;           vy = lam1 - a; }
                    else                             { vx = lam1 - d;   vy = c;        }
                    const vnorm = Math.sqrt(vx * vx + vy * vy);
                    if (vnorm > eps) {
                        vx /= vnorm; vy /= vnorm;
                        for (let col = 0; col < n; col++) {
                            const h0 = H[lo][col], h1 = H[hi][col];
                            H[lo][col] =  vx * h0 + vy * h1;
                            H[hi][col] = -vy * h0 + vx * h1;
                        }
                        for (let row = 0; row < n; row++) {
                            const h0 = H[row][lo], h1 = H[row][hi];
                            H[row][lo] = h0 * vx + h1 * vy;
                            H[row][hi] = -h0 * vy + h1 * vx;
                        }
                        for (let row = 0; row < n; row++) {
                            const q0 = Q[row][lo], q1 = Q[row][hi];
                            Q[row][lo] = q0 * vx + q1 * vy;
                            Q[row][hi] = -q0 * vy + q1 * vx;
                        }
                    }
                    H[hi][lo] = 0;
                    hi -= 2;
                    continue;
                }
            }

            let s, t;
            if (iterAtHi === 10) {
                const s_ex   = Math.abs(H[hi][hi-1]) + (hi > 1 ? Math.abs(H[hi-1][hi-2]) : 0);
                const hShift = dat1 * s_ex + H[hi][hi];
                s = 2 * hShift;
                t = hShift * hShift - dat2 * s_ex * s_ex;
            } else if (iterAtHi === 20) {
                const s_ex   = Math.abs(H[lo+1][lo]) + (lo+2 <= hi ? Math.abs(H[lo+2][lo+1]) : 0);
                const hShift = dat1 * s_ex + H[lo][lo];
                s = 2 * hShift;
                t = hShift * hShift - dat2 * s_ex * s_ex;
            } else if (iterAtHi > 30 && iterAtHi % 10 === 0) {
                const scale  = Math.abs(H[hi][hi]) + Math.abs(H[lo][lo]) + 1;
                const k      = (iterAtHi - 30) / 10 + 1;
                const seq    = ((k * 0.6180339887498949) % 1) - 0.5;
                const jitter = scale * seq;
                const hShift = H[hi][hi] + jitter;
                s = 2 * hShift;
                t = hShift * hShift + 0.1 * scale * scale;
            } else {
                s = H[hi-1][hi-1] + H[hi][hi];
                t = H[hi-1][hi-1] * H[hi][hi] - H[hi-1][hi] * H[hi][hi-1];
            }

            let x = H[lo][lo]*H[lo][lo] + H[lo][lo+1]*H[lo+1][lo] - s*H[lo][lo] + t;
            let y = H[lo+1][lo] * (H[lo][lo] + H[lo+1][lo+1] - s);
            let z = (lo+2 <= hi) ? H[lo+2][lo+1]*H[lo+1][lo] : 0;

            for (let k = lo; k < hi; k++) {
                const vLen = (k < hi - 1) ? 3 : 2;
                let v = [x, y, z].slice(0, vLen);
                let norm = Math.sqrt(v.reduce((a,b)=>a+b*b,0));
                if (norm < eps) {
                    if (k < hi-1) {
                        x = H[k+1][k];
                        y = H[k+2][k];
                        z = (k+3<=hi) ? H[k+3][k] : 0;
                    }
                    continue;
                }
                const alpha = v[0] >= 0 ? -norm : norm;
                v[0] -= alpha;
                norm = Math.sqrt(v.reduce((a,b)=>a+b*b,0));
                v = v.map(vi => vi / norm);
                const r0 = Math.max(k, lo);
                for (let j = 0; j < n; j++) {
                    let dot = v.reduce((s,vi,i) => s + vi * H[r0+i][j], 0) * 2;
                    for (let i = 0; i < vLen; i++) H[r0 + i][j] -= dot * v[i];
                }
                for (let i = 0; i < n; i++) {
                    let dot = v.reduce((s,vj,j) => s + H[i][k+j] * vj, 0) * 2;
                    for (let j = 0; j < vLen; j++) H[i][k + j] -= dot * v[j];
                }
                for (let i = 0; i < n; i++) {
                    let dot = v.reduce((s,vj,j) => s + Q[i][k+j] * vj, 0) * 2;
                    for (let j = 0; j < vLen; j++) Q[i][k + j] -= dot * v[j];
                }
                if (k < hi - 1) {
                    x = H[k + 1][k];
                    y = H[k + 2][k];
                    z = (k + 3 <= hi) ? H[k + 3][k] : 0;
                }
            }
            totalIter++;
            iterAtHi++;
        }

        if (totalIter >= maxIterGlobal && hi > 0) {
            console.warn(`Eig_Real_General: iteration budget exhausted with hi=${hi}. ` +
                        `Eigenvalues near this position may be inaccurate.`);
        }

        const eigenvalues = [];
        const schurIdx = [];
        let i = 0;
        
        while (i < n) {
            const subdiagNegligible = (i === n - 1) ||
                (Math.abs(H[i + 1][i]) <= Math.max(epsDefl * (Math.abs(H[i][i]) + Math.abs(H[i + 1][i + 1])), subFloor));

            if (subdiagNegligible) {
                eigenvalues.push(H[i][i]);
                schurIdx.push({type: 'r', idx: i});
                i++;
            } else {
                const tr = H[i][i] + H[i + 1][i + 1];
                const dt = H[i][i] * H[i + 1][i + 1] - H[i][i + 1] * H[i + 1][i];
                const re = tr / 2;
                const disc = tr * tr - 4 * dt;
                if (disc >= 0) {
                    const s = Math.sqrt(disc) / 2;
                    const lambda1 = re + s, lambda2 = re - s;
                    const a = H[i][i], b = H[i][i + 1], c = H[i + 1][i], d = H[i + 1][i + 1];
                    let vx, vy;
                    if (Math.abs(b) >= Math.abs(c)) { vx = b;            vy = lambda1 - a; }
                    else                             { vx = lambda1 - d; vy = c;            }
                    const vnorm = Math.sqrt(vx * vx + vy * vy);
                    if (vnorm > eps) {
                        vx /= vnorm; vy /= vnorm;
                        for (let col = 0; col < n; col++) {
                            const h0 = H[i][col], h1 = H[i + 1][col];
                            H[i][col]     =  vx * h0 + vy * h1;
                            H[i + 1][col] = -vy * h0 + vx * h1;
                        }
                        for (let row = 0; row < n; row++) {
                            const h0 = H[row][i], h1 = H[row][i + 1];
                            H[row][i]     = h0 * vx + h1 * vy;
                            H[row][i + 1] = -h0 * vy + h1 * vx;
                        }
                        for (let row = 0; row < n; row++) {
                            const q0 = Q[row][i], q1 = Q[row][i + 1];
                            Q[row][i]     = q0 * vx + q1 * vy;
                            Q[row][i + 1] = -q0 * vy + q1 * vx;
                        }
                    }
                    H[i + 1][i] = 0;
                    eigenvalues.push(lambda1);
                    eigenvalues.push(lambda2);
                    schurIdx.push({type: 'r', idx: i});     
                    schurIdx.push({type: 'r', idx: i + 1}); 
                } else {
                    const im = Math.sqrt(-disc) / 2;
                    eigenvalues.push(new ComplexNum(re, im));
                    eigenvalues.push(new ComplexNum(re, -im));
                    schurIdx.push({type: 'c', idx: i});
                    schurIdx.push({type: 'c', idx: i});
                }
                i += 2;
            }
        }

        const eigenvectors = [];
        for (let j = 0; j < eigenvalues.length; j++) {
            const si = schurIdx[j];
            if (si.type === 'r') {
                const lambda = eigenvalues[j];
                let y = new Array(n).fill(0); y[si.idx] = 1;
                let r = si.idx - 1;
                while (r >= 0) {
                    if (r > 0 && Math.abs(H[r][r-1]) > eps * (Math.abs(H[r-1][r-1]) + Math.abs(H[r][r]))) {
                        let sum0 = 0, sum1 = 0;
                        for (let c = r + 1; c <= si.idx; c++) {
                            sum0 += H[r-1][c] * y[c];
                            sum1 += H[r][c] * y[c];
                        }
                        const a = H[r-1][r-1] - lambda, b = H[r-1][r];
                        const cc = H[r][r-1],            d = H[r][r] - lambda;
                        const det = a * d - b * cc;
                        if (Math.abs(det) > eps) {
                            y[r-1] = (-sum0 * d + b * sum1) / det;
                            y[r]   = (-a * sum1 + cc * sum0) / det;
                        } else {
                            y[r-1] = 0; y[r] = 0;
                        }
                        r -= 2;
                    } else {
                        let sum = 0;
                        for (let c = r + 1; c <= si.idx; c++) sum += H[r][c] * y[c];
                        const d = H[r][r] - lambda;
                        y[r] = Math.abs(d) > eps ? -sum / d : 0;
                        r -= 1;
                    }
                }
                let v = new Array(n).fill(0);
                for (let r = 0; r < n; r++) for (let c = 0; c <= si.idx; c++) v[r] += Q[r][c] * y[c];
                const norm = Math.sqrt(v.reduce((a,b)=>a+b*b,0) || 1);
                v = v.map(x => x / norm);
                eigenvectors.push(v);
            } else {
                const blk = si.idx;
                const lambda = eigenvalues[j];
                let y = new Array(n).fill(null).map(() => new ComplexNum(0, 0));
                let c00 = new ComplexNum(H[blk][blk], 0).Subtract(lambda);
                let c01 = new ComplexNum(H[blk][blk + 1], 0);
                let c10 = new ComplexNum(H[blk + 1][blk], 0);
                let c11 = new ComplexNum(H[blk + 1][blk + 1], 0).Subtract(lambda);
                if (c01.Abs() >= c00.Abs() && c01.Abs() > eps) {
                    y[blk] = new ComplexNum(1, 0);
                    y[blk + 1] = c00.Multiply(-1).Divide(c01);
                } else if (c00.Abs() > eps) {
                    y[blk + 1] = new ComplexNum(1, 0);
                    y[blk] = c01.Multiply(-1).Divide(c00);
                } else if (c11.Abs() >= c10.Abs() && c11.Abs() > eps) {
                    y[blk] = new ComplexNum(1, 0);
                    y[blk + 1] = c10.Multiply(-1).Divide(c11);
                } else if (c10.Abs() > eps) {
                    y[blk + 1] = new ComplexNum(1, 0);
                    y[blk] = c11.Multiply(-1).Divide(c10);
                } else {
                    // Fully diagonal block: this eigenvalue occupies row blk
                    y[blk] = new ComplexNum(1, 0);
                }
                let r = blk - 1;
                while (r >= 0) {
                    if (r > 0 && Math.abs(H[r][r - 1]) > eps * (Math.abs(H[r - 1][r - 1]) + Math.abs(H[r][r]))) {
                        let sum0 = new ComplexNum(0, 0), sum1 = new ComplexNum(0, 0);
                        for (let c = r + 1; c <= blk + 1; c++) {
                            sum0 = sum0.Add(new ComplexNum(H[r - 1][c], 0).Multiply(y[c]));
                            sum1 = sum1.Add(new ComplexNum(H[r][c], 0).Multiply(y[c]));
                        }
                        const a  = new ComplexNum(H[r - 1][r - 1], 0).Subtract(lambda);
                        const b  = new ComplexNum(H[r - 1][r], 0);
                        const cc = new ComplexNum(H[r][r - 1], 0);
                        const d  = new ComplexNum(H[r][r], 0).Subtract(lambda);
                        const det = a.Multiply(d).Subtract(b.Multiply(cc));
                        if (det.Abs() > eps) {
                            y[r - 1] = sum0.Multiply(-1).Multiply(d).Add(b.Multiply(sum1)).Divide(det);
                            y[r]     = a.Multiply(sum1.Multiply(-1)).Add(cc.Multiply(sum0)).Divide(det);
                        } else {
                            y[r - 1] = new ComplexNum(0, 0);
                            y[r]     = new ComplexNum(0, 0);
                        }
                        r -= 2;
                    } else {
                        let sum = new ComplexNum(0, 0);
                        for (let c = r + 1; c <= blk + 1; c++) sum = sum.Add(new ComplexNum(H[r][c], 0).Multiply(y[c]));
                        const d = new ComplexNum(H[r][r], 0).Subtract(lambda);
                        y[r] = d.Abs() > eps ? sum.Multiply(-1).Divide(d) : new ComplexNum(0, 0);
                        r -= 1;
                    }
                }
                let v = new Array(n).fill(null).map(() => new ComplexNum(0, 0));
                for (let r = 0; r < n; r++) {
                    for (let c = 0; c <= blk + 1; c++) v[r] = v[r].Add(y[c].Multiply(Q[r][c]));
                }
                let nrm = Math.sqrt(v.reduce((s, z) => s + z.Re*z.Re + z.Im*z.Im, 0) || 1);
                v = v.map(z => z.Multiply(1 / nrm));
                {
                    let maxAbs = -1, maxIdx = 0;
                    for (let r = 0; r < n; r++) {
                        const m = v[r].Abs();
                        if (m > maxAbs) { maxAbs = m; maxIdx = r; }
                    }
                    if (maxAbs > eps) {
                        const theta = v[maxIdx].Angle();
                        const rot = new ComplexNum(Math.cos(-theta), Math.sin(-theta));
                        v = v.map(z => z.Multiply(rot));
                    }
                }
                eigenvectors.push(v);
            }
        }

        function SolveShifted(Amat, lamRe, lamIm, b, m) {
            const M = new Array(m);
            const r = new Array(m);
            for (let i = 0; i < m; i++) {
                M[i] = new Array(m);
                for (let jj = 0; jj < m; jj++) {
                    const re = Amat[i][jj] - (i === jj ? lamRe : 0);
                    const im = (i === jj ? -lamIm : 0);
                    M[i][jj] = new ComplexNum(re, im);
                }
                r[i] = new ComplexNum(b[i].Re, b[i].Im);
            }
            let ainf = 0;
            for (let i = 0; i < m; i++) for (let jj = 0; jj < m; jj++) { const av = Math.abs(Amat[i][jj]); if (av > ainf) ainf = av; }
            const pivFloor = (ainf + 1) * Number.EPSILON;
            for (let col = 0; col < m; col++) {
                let piv = col, mx = M[col][col].Abs();
                for (let k = col + 1; k < m; k++) {
                    const a = M[k][col].Abs();
                    if (a > mx) { mx = a; piv = k; }
                }
                if (piv !== col) {
                    const tM = M[col]; M[col] = M[piv]; M[piv] = tM;
                    const tR = r[col]; r[col] = r[piv]; r[piv] = tR;
                }
                if (M[col][col].Abs() < pivFloor) { M[col][col] = new ComplexNum(pivFloor, 0); }
                for (let k = col + 1; k < m; k++) {
                    const f = M[k][col].Divide(M[col][col]);
                    for (let jj = col; jj < m; jj++) M[k][jj] = M[k][jj].Subtract(f.Multiply(M[col][jj]));
                    r[k] = r[k].Subtract(f.Multiply(r[col]));
                }
            }
            const w = new Array(m);
            for (let i = m - 1; i >= 0; i--) {
                let sum = r[i];
                for (let jj = i + 1; jj < m; jj++) sum = sum.Subtract(M[i][jj].Multiply(w[jj]));
                w[i] = sum.Divide(M[i][i]);
            }
            let nn = 0;
            for (let i = 0; i < m; i++) nn += w[i].Re * w[i].Re + w[i].Im * w[i].Im;
            nn = Math.sqrt(nn) || 1;
            for (let i = 0; i < m; i++) w[i] = w[i].Multiply(1 / nn);
            return w;
        }

        function relResid(Amat, lamRe, lamIm, vec, m) {
            let s = 0;
            for (let i = 0; i < m; i++) {
                let re = 0, im = 0;
                for (let k = 0; k < m; k++) { re += Amat[i][k] * vec[k].Re; im += Amat[i][k] * vec[k].Im; }
                re -= (lamRe * vec[i].Re - lamIm * vec[i].Im);
                im -= (lamRe * vec[i].Im + lamIm * vec[i].Re);
                s += re * re + im * im;
            }
            return Math.sqrt(s);
        }

        for (let j = 0; j < eigenvalues.length; j++) {
            const lam   = eigenvalues[j];
            const isC   = (lam instanceof ComplexNum);
            const lamRe = isC ? lam.Re : lam;
            const lamIm = isC ? lam.Im : 0;

            let v  = eigenvectors[j].map(z => (z instanceof ComplexNum) ? new ComplexNum(z.Re, z.Im) : new ComplexNum(z, 0));
            let rv = relResid(A, lamRe, lamIm, v, n);

            let seedState = 0x9e3779b9 ^ (j * 0x85ebca6b);   // deterministic PRNG seed
            const rnd = () => { seedState ^= seedState << 13; seedState ^= seedState >>> 17; seedState ^= seedState << 5; return ((seedState >>> 0) / 4294967296) * 2 - 1; };

            for (let attempt = 0; attempt <= 5 && rv > 1e-13; attempt++) {
                let s = (attempt === 0)
                    ? v.map(z => new ComplexNum(z.Re, z.Im))
                    : Array.from({ length: n }, () => new ComplexNum(rnd(), isC ? rnd() : 0));

                for (let pass = 0; pass < 4 && rv > 1e-13; pass++) {
                    const w  = SolveShifted(A, lamRe, lamIm, s, n);
                    const rw = relResid(A, lamRe, lamIm, w, n);
                    if (!Number.isFinite(rw)) break;
                    s = w;
                    if (rw < rv) { v = w; rv = rw; }   
                    if (rw > 0.5 * rv && attempt > 0) break;
                }
            }

            eigenvectors[j] = isC ? v : v.map(z => z.Re);
        }

        return { eigenvalues, eigenvectors };
    }

    function Eig_Complex_Hermitian_Tridiag(A) {
        const n = A.length;
        const tol = 1e-14;

        const phase = new Array(n);

        phase[0] = new ComplexNum(1, 0);

        for (let i = 0; i < n - 1; i++)
        {
            const e =
                (A[i][i + 1] instanceof ComplexNum)
                    ? A[i][i + 1]
                    : new ComplexNum(A[i][i + 1], 0);

            const mag = e.Abs();

            if (mag <= tol)
            {
                phase[i + 1] = phase[i];
            }
            else
            {
                const unit = e.Conj().Divide(mag);

                phase[i + 1] =
                    phase[i].Multiply(unit);
            }
        }

        const T = Array.from(
            { length: n },
            () => new Array(n).fill(0)
        );

        for (let i = 0; i < n; i++)
        {
            T[i][i] =
                (A[i][i] instanceof ComplexNum)
                    ? A[i][i].Re
                    : A[i][i];
        }

        for (let i = 0; i < n - 1; i++)
        {
            const e =
                (A[i][i + 1] instanceof ComplexNum)
                    ? A[i][i + 1]
                    : new ComplexNum(A[i][i + 1], 0);

            const val = e.Abs();

            T[i][i + 1] = val;
            T[i + 1][i] = val;
        }

        const res = Eig_Real_Symm_Tridiag(T);

        const eigenvectors = [];

        for (let k = 0; k < res.eigenvectors.length; k++)
        {
            const vr = res.eigenvectors[k];
            const vc = new Array(n);

            for (let i = 0; i < n; i++)
            {
                vc[i] = phase[i].Multiply(vr[i]);
            }

            eigenvectors.push(vc);
        }

        return {
            eigenvalues: res.eigenvalues,
            eigenvectors
        };
    }

    function Eig_Complex_Hermitian_PosDef(A) {

        const n = A.length;

        const hessResult = Hess(A, { auto: false,  isReal: false,   isSymmHermi: true,   tol: 1e-14 } );

        const H = hessResult.H;
        const Q = hessResult.Q;

        const tridiagResult   = Eig_Complex_Hermitian_Tridiag(H);
        const eigenvalues     = tridiagResult.eigenvalues;
        const eigenvectors_H  = tridiagResult.eigenvectors;
        const eigenvectors    = new Array(n);

        for (let k = 0; k < n; k++) {
            const z = eigenvectors_H[k];
            const x = new Array(n);

            for (let i = 0; i < n; i++) {
                let sum = new ComplexNum(0, 0);

                for (let j = 0; j < n; j++) {
                    const qij = (Q[i][j] instanceof ComplexNum)  ?   Q[i][j]   : new ComplexNum(Q[i][j], 0);
                    const zj  = (z[j] instanceof ComplexNum)     ?   z[j]      : new ComplexNum(z[j], 0);
                    sum       = sum.Add(qij.Multiply(zj));
                }
                x[i] = sum;
            }

            let normSquared = 0.0;

            for (let i = 0; i < n; i++) {
                normSquared +=  x[i].Re * x[i].Re +  x[i].Im * x[i].Im;
            }

            const norm = Math.sqrt(normSquared);

            if (norm > 0.0) {
                const inverseNorm = 1.0 / norm;

                for (let i = 0; i < n; i++) {
                    x[i] = x[i].Multiply(inverseNorm);
                }
            }

            let maxIndex = 0;
            let maxMagnitude = x[0].Abs();

            for (let i = 1; i < n; i++) {
                const magnitude = x[i].Abs();

                if (magnitude > maxMagnitude) {
                    maxMagnitude = magnitude;
                    maxIndex = i;
                }
            }

            if (maxMagnitude > 0.0) {
                const theta = x[maxIndex].Angle();

                const phaseRotation = new ComplexNum( Math.cos(-theta), Math.sin(-theta) );

                for (let i = 0; i < n; i++) {
                    x[i] = x[i].Multiply(phaseRotation);
                }

                x[maxIndex] = new ComplexNum(x[maxIndex].Re, 0);
            }

            eigenvectors[k] = x;
        }

        return {
            eigenvalues,
            eigenvectors
        };
    }

    function Eig_Complex_Hermitian(A) {

        const n = A.length;

        const hessResult = Hess(A, { auto: false,  isReal: false,  isSymmHermi: true,  tol: 1e-14 });

        const H = hessResult.H;
        const Q = hessResult.Q;

        const tridiagResult = Eig_Complex_Hermitian_Tridiag(H);

        const eigenvalues    = tridiagResult.eigenvalues;
        const tridiagVectors = tridiagResult.eigenvectors;
        const eigenvectors   = new Array(n);

        for (let k = 0; k < n; k++) {
            const z = tridiagVectors[k];
            const x = new Array(n);

            for (let i = 0; i < n; i++) {
                let sum = new ComplexNum(0, 0);

                for (let j = 0; j < n; j++) {
                    const qij = (Q[i][j] instanceof ComplexNum)    ? Q[i][j]    : new ComplexNum(Q[i][j], 0);
                    const zj  = (z[j] instanceof ComplexNum)       ? z[j]       : new ComplexNum(z[j], 0);

                    sum = sum.Add(qij.Multiply(zj));
                }

                x[i] = sum;
            }

            let normSquared = 0.0;

            for (let i = 0; i < n; i++) {
                normSquared +=  x[i].Re * x[i].Re + x[i].Im * x[i].Im;
            }

            const norm = Math.sqrt(normSquared);

            if (norm > 0.0) {
                const inverseNorm = 1.0 / norm;

                for (let i = 0; i < n; i++) {
                    x[i] = x[i].Multiply(inverseNorm);
                }
            }

            let maxIndex = 0;
            let maxMagnitude = x[0].Abs();

            for (let i = 1; i < n; i++) {
                const magnitude = x[i].Abs();

                if (magnitude > maxMagnitude) {
                    maxMagnitude = magnitude;
                    maxIndex = i;
                }
            }

            if (maxMagnitude > 0.0) {
                const theta = x[maxIndex].Angle();

                const phaseRotation = new ComplexNum(Math.cos(-theta), Math.sin(-theta) );

                for (let i = 0; i < n; i++) {
                    x[i] = x[i].Multiply(phaseRotation);
                }

                x[maxIndex] = new ComplexNum( Math.abs(x[maxIndex].Re), 0 );
            }

            eigenvectors[k] = x;
        }

        return {
            eigenvalues,
            eigenvectors
        };
    }

    function Eig_Complex_General(A, tol) {
       
        const n = A.length;

        const eps = (tol != null) ? tol : 1e-14;

        const deflationTolerance = Math.max( eps, 10.0 * n * Number.EPSILON );
       
        const maxIterationsPerEigenvalue = Math.max(100, 100 * n);

        function ToComplex(value) {
            return (value instanceof ComplexNum)   ? new ComplexNum(value.Re, value.Im)   : new ComplexNum(value, 0);
        }

        function ComplexZero() {
            return new ComplexNum(0, 0);
        }

        function ComplexOne() {
            return new ComplexNum(1, 0);
        }

        function ComplexAbs(value) {
            return (value instanceof ComplexNum)
                ? value.Abs()
                : Math.abs(value);
        }

        function ComplexSqrt(value) {
            const z = ToComplex(value);
            const x = z.Re;
            const y = z.Im;

            if (x === 0.0 && y === 0.0)
            {
                return ComplexZero();
            }

            const magnitude = Math.hypot(x, y);

            let realPart;
            let imagPart;

            if (x >= 0.0)
            {
                realPart = Math.sqrt(0.5 * (magnitude + x));
                imagPart = y / (2.0 * realPart);
            }
            else
            {
                imagPart = Math.sqrt(0.5 * (magnitude - x));

                if (y < 0.0)
                {
                    imagPart = -imagPart;
                }

                realPart = y / (2.0 * imagPart);
            }

            return new ComplexNum(realPart, imagPart);
        }

        function ComplexIdentity(size) {
            const I = new Array(size);

            for (let i = 0; i < size; i++)
            {
                I[i] = new Array(size);

                for (let j = 0; j < size; j++)
                {
                    I[i][j] = (i === j)
                        ? ComplexOne()
                        : ComplexZero();
                }
            }

            return I;
        }

        function CopyComplexMatrix(matrix) {
            const numberOfRows = matrix.length;
            const numberOfColumns = matrix[0].length;

            const result = new Array(numberOfRows);

            for (let i = 0; i < numberOfRows; i++)
            {
                result[i] = new Array(numberOfColumns);

                for (let j = 0; j < numberOfColumns; j++)
                {
                    result[i][j] = ToComplex(matrix[i][j]);
                }
            }

            return result;
        }

        /*
        * Computes C = A*B for complex-valued matrices.
        */
        function MultiplyComplexMatrices(matrixA, matrixB) {
            const numberOfRows = matrixA.length;
            const commonSize = matrixB.length;
            const numberOfColumns = matrixB[0].length;

            const result = new Array(numberOfRows);

            for (let i = 0; i < numberOfRows; i++)
            {
                result[i] = new Array(numberOfColumns);

                for (let j = 0; j < numberOfColumns; j++)
                {
                    let sum = ComplexZero();

                    for (let k = 0; k < commonSize; k++)
                    {
                        sum = sum.Add(
                            ToComplex(matrixA[i][k]).Multiply(
                                ToComplex(matrixB[k][j])
                            )
                        );
                    }

                    result[i][j] = sum;
                }
            }

            return result;
        }

        function MultiplyComplexMatrixVector(matrix, vector) {
            const numberOfRows = matrix.length;
            const numberOfColumns = vector.length;

            const result = new Array(numberOfRows);

            for (let i = 0; i < numberOfRows; i++)
            {
                let sum = ComplexZero();

                for (let j = 0; j < numberOfColumns; j++)
                {
                    sum = sum.Add(
                        ToComplex(matrix[i][j]).Multiply(
                            ToComplex(vector[j])
                        )
                    );
                }

                result[i] = sum;
            }

            return result;
        }

        function NormalizeComplexVector(vector) {
            let normSquared = 0.0;

            for (let i = 0; i < vector.length; i++)
            {
                normSquared +=
                    vector[i].Re * vector[i].Re +
                    vector[i].Im * vector[i].Im;
            }

            const norm = Math.sqrt(normSquared);

            if (norm === 0.0 || !Number.isFinite(norm))
            {
                return vector;
            }

            const inverseNorm = 1.0 / norm;

            for (let i = 0; i < vector.length; i++)
            {
                vector[i] = vector[i].Multiply(inverseNorm);
            }

            return vector;
        }

        function ApplyDeterministicPhase(vector) {
            let maxIndex = 0;
            let maxMagnitude = vector[0].Abs();

            for (let i = 1; i < vector.length; i++)
            {
                const magnitude = vector[i].Abs();

                if (magnitude > maxMagnitude)
                {
                    maxMagnitude = magnitude;
                    maxIndex = i;
                }
            }

            if (maxMagnitude === 0.0)
            {
                return vector;
            }

            const theta = vector[maxIndex].Angle();

            const phaseRotation = new ComplexNum(
                Math.cos(-theta),
                Math.sin(-theta)
            );

            for (let i = 0; i < vector.length; i++)
            {
                vector[i] = vector[i].Multiply(phaseRotation);
            }

            vector[maxIndex] = new ComplexNum(
                Math.abs(vector[maxIndex].Re),
                0
            );

            return vector;
        }

        function TrailingShift(H, activeSize) {
            if (activeSize === 1)
            {
                return ToComplex(H[0][0]);
            }

            const i = activeSize - 2;
            const j = activeSize - 1;

            const a = ToComplex(H[i][i]);
            const b = ToComplex(H[i][j]);
            const c = ToComplex(H[j][i]);
            const d = ToComplex(H[j][j]);

            const trace = a.Add(d);
            const diagonalDifference = a.Subtract(d);

            const discriminant = diagonalDifference
                .Multiply(diagonalDifference)
                .Add(
                    b.Multiply(c).Multiply(4.0)
                );

            const root = ComplexSqrt(discriminant);

            const lambda1 = trace.Add(root).Multiply(0.5);
            const lambda2 = trace.Subtract(root).Multiply(0.5);

            /*
            * Wilkinson-style complex shift: choose the eigenvalue of
            * the trailing block nearest to H[j][j].
            */
            const distance1 = lambda1.Subtract(d).Abs();
            const distance2 = lambda2.Subtract(d).Abs();

            return (distance1 <= distance2)
                ? lambda1
                : lambda2;
        }

        const hessResult = Hess(
            A,
            {
                auto        : false,
                isReal      : false,
                isSymmHermi : false,
                tol         : eps
            }
        );

        let H = CopyComplexMatrix(hessResult.H);
        const Q0 = CopyComplexMatrix(hessResult.Q);

        let U = ComplexIdentity(n);

        let activeSize = n;
        let iterationsAtCurrentSize = 0;

        while (activeSize > 1) {
            const last = activeSize - 1;

            const subDiagonalMagnitude =
                H[last][last - 1].Abs();

            const diagonalScale =
                H[last - 1][last - 1].Abs() +
                H[last][last].Abs();

            const deflationScale = Math.max(
                diagonalScale,
                1.0
            );

            if (
                subDiagonalMagnitude <=
                deflationTolerance * deflationScale
            )
            {
                H[last][last - 1] = ComplexZero();

                activeSize--;
                iterationsAtCurrentSize = 0;

                continue;
            }

            iterationsAtCurrentSize++;

            if (
                iterationsAtCurrentSize >
                maxIterationsPerEigenvalue
            )
            {
                throw new Error(
                    "Eig_Complex_General: QR iteration did not " +
                    "converge at active index " + last + "."
                );
            }

            let shift = TrailingShift(H, activeSize);

            if (iterationsAtCurrentSize % 30 === 0)
            {
                const magnitude =
                    H[last][last - 1].Abs() +
                    (
                        activeSize > 2
                            ? H[last - 1][last - 2].Abs()
                            : 0.0
                    );

                const angle =
                    iterationsAtCurrentSize *
                    0.6180339887498949;

                const perturbation = new ComplexNum(
                    magnitude * Math.cos(angle),
                    magnitude * Math.sin(angle)
                );

                shift = H[last][last].Add(perturbation);
            }

            const shiftedBlock = new Array(activeSize);

            for (let i = 0; i < activeSize; i++)
            {
                shiftedBlock[i] = new Array(activeSize);

                for (let j = 0; j < activeSize; j++)
                {
                    shiftedBlock[i][j] = ToComplex(H[i][j]);

                    if (i === j)
                    {
                        shiftedBlock[i][j] =
                            shiftedBlock[i][j].Subtract(shift);
                    }
                }
            }

            const qrResult = QR(
                shiftedBlock,
                {
                    auto          : false,
                    isReal        : false,
                    isSymmHermi   : false,
                    isTridiagonal : false,
                    ecoSize       : false,
                    tol           : eps
                }
            );

            const Qk = CopyComplexMatrix(qrResult.Q);

            const rightUpdated = new Array(n);

            for (let i = 0; i < n; i++)
            {
                rightUpdated[i] = new Array(activeSize);

                for (let j = 0; j < activeSize; j++)
                {
                    let sum = ComplexZero();

                    for (let k = 0; k < activeSize; k++)
                    {
                        sum = sum.Add(
                            H[i][k].Multiply(Qk[k][j])
                        );
                    }

                    rightUpdated[i][j] = sum;
                }
            }

            for (let i = 0; i < n; i++)
            {
                for (let j = 0; j < activeSize; j++)
                {
                    H[i][j] = rightUpdated[i][j];
                }
            }

            const leftUpdated = new Array(activeSize);

            for (let i = 0; i < activeSize; i++)
            {
                leftUpdated[i] = new Array(n);

                for (let j = 0; j < n; j++)
                {
                    let sum = ComplexZero();

                    for (let k = 0; k < activeSize; k++)
                    {
                        sum = sum.Add(
                            Qk[k][i].Conj().Multiply(H[k][j])
                        );
                    }

                    leftUpdated[i][j] = sum;
                }
            }

            for (let i = 0; i < activeSize; i++)
            {
                for (let j = 0; j < n; j++)
                {
                    H[i][j] = leftUpdated[i][j];
                }
            }

            const updatedU = new Array(n);

            for (let i = 0; i < n; i++)
            {
                updatedU[i] = new Array(activeSize);

                for (let j = 0; j < activeSize; j++)
                {
                    let sum = ComplexZero();

                    for (let k = 0; k < activeSize; k++)
                    {
                        sum = sum.Add(
                            U[i][k].Multiply(Qk[k][j])
                        );
                    }

                    updatedU[i][j] = sum;
                }
            }

            for (let i = 0; i < n; i++)
            {
                for (let j = 0; j < activeSize; j++)
                {
                    U[i][j] = updatedU[i][j];
                }
            }

            for (let i = 2; i < activeSize; i++)
            {
                for (let j = 0; j < i - 1; j++)
                {
                    const localScale =
                        H[i][i].Abs() +
                        H[j][j].Abs() +
                        1.0;

                    if (
                        H[i][j].Abs() <=
                        100.0 * Number.EPSILON * localScale
                    )
                    {
                        H[i][j] = ComplexZero();
                    }
                }
            }
        }

        const eigenvalues = new Array(n);

        for (let k = 0; k < n; k++)
        {
            eigenvalues[k] = ToComplex(H[k][k]);
        }

        const Z = MultiplyComplexMatrices(Q0, U);

        const eigenvectors = new Array(n);

        let schurNorm = 0.0;

        for (let i = 0; i < n; i++)
        {
            let rowSum = 0.0;

            for (let j = 0; j < n; j++)
            {
                rowSum += H[i][j].Abs();
            }

            schurNorm = Math.max(schurNorm, rowSum);
        }

        const pivotFloor = Math.max(
            Number.MIN_VALUE,
            Number.EPSILON * Math.max(schurNorm, 1.0)
        );

        for (let eigenIndex = 0; eigenIndex < n; eigenIndex++)
        {
            const lambda = eigenvalues[eigenIndex];

            const y = new Array(n);

            for (let i = 0; i < n; i++)
            {
                y[i] = ComplexZero();
            }

            y[eigenIndex] = ComplexOne();

            for (let i = eigenIndex - 1; i >= 0; i--)
            {
                let sum = ComplexZero();

                for (let j = i + 1; j <= eigenIndex; j++)
                {
                    sum = sum.Add(
                        H[i][j].Multiply(y[j])
                    );
                }

                let denominator = H[i][i].Subtract(lambda);

                if (denominator.Abs() < pivotFloor)
                {
                    let angle = denominator.Angle();

                    if (denominator.Abs() === 0.0)
                    {
                        angle =
                            (i + 1) *
                            0.6180339887498949;
                    }

                    denominator = new ComplexNum(
                        pivotFloor * Math.cos(angle),
                        pivotFloor * Math.sin(angle)
                    );
                }

                y[i] = sum
                    .Multiply(-1.0)
                    .Divide(denominator);

                if (y[i].Abs() > 1e100)
                {
                    for (let j = i; j <= eigenIndex; j++)
                    {
                        y[j] = y[j].Multiply(1e-100);
                    }
                }
            }

            NormalizeComplexVector(y);

            let x = MultiplyComplexMatrixVector(Z, y);

            NormalizeComplexVector(x);
            ApplyDeterministicPhase(x);

            eigenvectors[eigenIndex] = x;
        }

        return {
            eigenvalues,
            eigenvectors
        };
    }

    }
//-------------------------------------------------------------------------------------------------

