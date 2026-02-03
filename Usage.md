## Reformatting the formula outputs 

The `DataFrame` object containing all splits and either numerical or symbolic expressions for CFs can be reformatted for subsequent analysis by different programs. The `export_symbolic_format()` function takes as input the `HybridNetwork` and the formula `DataFrame`, and exports them into a `csv` file or reformats them for use in `Macaulay2`, `SINGULAR`, and/or `MATLAB`.  For example, using the same network `net` from [Quick start](Quick-start) page, we can get the CF parametrizations symbolically:

```@julia
julia> export_symbolic_format(net,df, inheritancecorrelation=0.0, macaulay2=true, multigraded=false, matlab=true, singular=true, csv=false)
```

This command creates two files in the current working directory: `symCF_output_macaulay2.m2`, `symCF_output_matlab.m`, `symCF_output_singular.sing`. Note that the `inheritancecorrelation` used in forming the symbolic equations must be provided, unless its value is the default `inheritancecorrelation=0`. For the specified network `net, the Macaulay2 output file contains the following lines of code:
<details>

<summary>Example of Macaulay2 output</summary>

```
R = QQ[G1,X1,X2,X3,C_1..C_15]
I = ideal((((X1)/3)*G1+(1-2*(X2)/3)*(1-G1))-C_1,
(((X1)/3)*G1+((X2)/3)*(1-G1))-C_2,
((1-2*(X1)/3)*G1+((X2)/3)*(1-G1))-C_3,
(((X1)/3)*G1+(1-2*(X2)/3)*(1-G1))-C_4,
(((X1)/3)*G1+((X2)/3)*(1-G1))-C_5,
((1-2*(X1)/3)*G1+((X2)/3)*(1-G1))-C_6,
((1-2*(X3)/3)*G1+(1-2*(X3*X2)/3)*(1-G1))-C_7,
(((X3)/3)*G1+((X3*X2)/3)*(1-G1))-C_8,
(((X3)/3)*G1+((X3*X2)/3)*(1-G1))-C_9,
(1-2*(X3)/3)-C_10,
((X3)/3)-C_11,
((X3)/3)-C_12,
((1-2*(X3*X1)/3)*G1+(1-2*(X3)/3)*(1-G1))-C_13,
(((X3*X1)/3)*G1+((X3)/3)*(1-G1))-C_14,
(((X3*X1)/3)*G1+((X3)/3)*(1-G1))-C_15);
G = eliminate (I, {G1,X1,X2,X3})
S = QQ[C_1..C_15]
J = sub(G,S)
dim J
```

</details>

With Macaulay2 installed, the `symCF_output_macaulay2.m2` file is easily run. This file computes the kernel $I$ of the CF parametrization map, and outputs the dimension of the variety $V(I)$.   For example, running the followingin a terminal
```
m2 < symCF_output_macaulay2.m2 > out.txt
```
gives the output which, depending on argument values, might look like:

**!!!!!!!!  AE/IN, I think we should only give two CF formulas, C1 and C2, if possible.  This is a long block.  !!!!!!!!!!!**

```
i1 : R = QQ[G1,G2,X10,X11,X13,X14,X3,X6,X7,X8,X9,C_1..C_15]
o1 =  R
o1 :  PolynomialRing 
i2 : I = ideal(
(((X3)/3)*G1+(((((X8*X3)*G2)*(G2*(1-(0/1))+(0/1)))*(((X14*X11*X9)/3)))+((((X8*X3)*(1-G2))*G2*(1-(0/1)))*(((X14*X11)/3)+((X14*X11)/3)))+((((X8*X3)*(1-G2))*((1-G2)*(1-(0/1))+(0/1)))*(((X14*X11*X10)/3))))*(1-G1))-C_1,
(((X3)/3)*G1+(((((X8*X3)*G2)*(G2*(1-(0/1))+(0/1)))*(((X14*X11*X9)/3)))+((((X8*X3)*(1-G2))*G2*(1-(0/1)))*(((X14*X11)/3)+((X14*X11)/3)))+((((X8*X3)*(1-G2))*((1-G2)*(1-(0/1))+(0/1)))*(((X14*X11*X10)/3))))*(1-G1))-C_2,
.
.
.
o2 :  Ideal of R
i3 : G = eliminate (I, {G1,G2,X10,X11,X13,X14,X3,X6,X7,X8,X9})
i4 : S = QQ[C_1..C_15]
i5 : J = sub(G,S)
i6 : dim J
o6 =  3
```
`SINGULAR` is a popular computer algebra system that some researchers may prefer to `Macaulay2`. So the option `singular=true` generates the `symCF_output_singular.sing` file, which can be run on a SINGULAR platform. An example of lines of code contained in the SINGULAR output file is as follows:
<details>

<summary>Example of SINGULAR output</summary>

```
ring R = 0, (G1,X1,X2,X3,C1,C2,C3,C4,C5,C6,C7,C8,C9,C10,C11,C12,C13,C14,C15), dp;
ideal I = 
(((X1)/3)*G1+(1-2*(X2)/3)*(1-G1))-C1,
(((X1)/3)*G1+((X2)/3)*(1-G1))-C2,
((1-2*(X1)/3)*G1+((X2)/3)*(1-G1))-C3,
(((X1)/3)*G1+(1-2*(X2)/3)*(1-G1))-C4,
(((X1)/3)*G1+((X2)/3)*(1-G1))-C5,
((1-2*(X1)/3)*G1+((X2)/3)*(1-G1))-C6,
((1-2*(X3)/3)*G1+(1-2*(X3*X2)/3)*(1-G1))-C7,
(((X3)/3)*G1+((X3*X2)/3)*(1-G1))-C8,
(((X3)/3)*G1+((X3*X2)/3)*(1-G1))-C9,
(1-2*(X3)/3)-C10,
((X3)/3)-C11,
((X3)/3)-C12,
((1-2*(X3*X1)/3)*G1+(1-2*(X3)/3)*(1-G1))-C13,
(((X3*X1)/3)*G1+((X3)/3)*(1-G1))-C14,
(((X3*X1)/3)*G1+((X3)/3)*(1-G1))-C15;
ideal G = eliminate (I, G1*X1*X2*X3);
ring S = 0, (C1,C2,C3,C4,C5,C6,C7,C8,C9,C10,C11,C12,C13,C14,C15), dp;
ideal J = imap(R, G);
int dimJ = dim(J);
dimJ;
```

</details>
 
Any Gröbner basis computation can be time-consuming and may not terminate. To get a (lower bound on the) dimension of the variety defined by the CF parametrization map, one can instead compute the rank of the Jacobian of the parameterization map at a general point.  A MATLAB script file `symCF_output_matlab.m` to compute this is created when the argument `matlab=true` is added as an `export_symbolic_format` function option.  The MATLAB script can do the dimension computation symbolically if the Symbolic Math Toolbox is installed, or numerically otherwise.
An example of the MATLAB script file `symCF_output_matlab.m` produced is as follows:  

<details>

<summary> An example of SMATLAB output </summary>

```
clc
% Declare variables
syms G1 X1 X2 X3 C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11 C12 C13 C14 C15 

%%% Got "Unrecognized function or variable 'syms'" error msg? Uncomment the next line to fix it
% restoredefaultpath

% matrix of generating polynomials
F=[(((X1)/3)*G1+(1-2*(X2)/3)*(1-G1))-C1,
(((X1)/3)*G1+((X2)/3)*(1-G1))-C2,
((1-2*(X1)/3)*G1+((X2)/3)*(1-G1))-C3,
(((X1)/3)*G1+(1-2*(X2)/3)*(1-G1))-C4,
(((X1)/3)*G1+((X2)/3)*(1-G1))-C5,
((1-2*(X1)/3)*G1+((X2)/3)*(1-G1))-C6,
((1-2*(X3)/3)*G1+(1-2*(X3*X2)/3)*(1-G1))-C7,
(((X3)/3)*G1+((X3*X2)/3)*(1-G1))-C8,
(((X3)/3)*G1+((X3*X2)/3)*(1-G1))-C9,
(1-2*(X3)/3)-C10,
((X3)/3)-C11,
((X3)/3)-C12,
((1-2*(X3*X1)/3)*G1+(1-2*(X3)/3)*(1-G1))-C13,
(((X3*X1)/3)*G1+((X3)/3)*(1-G1))-C14,
(((X3*X1)/3)*G1+((X3)/3)*(1-G1))-C15];

% Array of all variables
V=[G1 X1 X2 X3 C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11 C12 C13 C14 C15]

% Compute dimension
CoalDim(F,V)

%% The function that numerically computes the dimension of the variety defined by our CF parametrization
function CoalDim(c, d)
    n_equations = length(c); % number of equations (or number of C's in the ideal)
    n_parameters = length(d) - n_equations;% number of parameters in X's and R's
    a = n_parameters;
    b = n_equations;
    JF = jacobian(c, d);
    B = [zeros(b,a) -eye(b)];
    rk = rank([JF; B]); % nxn that varnish (Check)
    sz = size([JF; B]); % The size function returns the dimensions of an array (we take the second entry)
    "The dimension of the variety is " + string(a - (sz(2) - double(rk)))
end
```

</details>

If one is interested in finding some `CF invariants`, elements of the ideal $I$ corresponding to the CF parameterized variety, without computing the full ideal, a Multigraded Implicitization Macaulay2 package can be used to find generators of bounded degree.
**!!!!!!!!!!!  AE/IN: Is that last sentence true? !!!!!!!!!!!!!**

Setting the argument `multigraded=true` produces a Macaulay2 file named `symCF_output_im.m2` with this capability. An example of the content of `symCF_output_im.m2` file for `net` is:

**!!!!!!!!! AE/IN: I think we should delete the next lines.  We want to show what our code does, not the output of running M2.  But I am not totally sure about this one.  !!!!!!!!!!!!!!!!**

For example, this is an output from running a `symCF_output_im.m2` file in `Macaulay2` to find the degree 1 graded piece of the ideal of our CF parametrization:

<details>

<summary>Example output</summary>

```
o1 = MultigradedImplicitization
o2 = R
o2 : PolynomialRing
o3 = S
o3 : PolynomialRing
o6 : RingMap R <-- S
warning: computation begun over finite field. resulting polynomials may not lie in the ideal
computing total degree: 1
number of monomials = 16
number of distinct multidegrees = 1
 -- .00283925s elapsed
 -- used 0.05031s (cpu); 0.0503042s (thread); 0s (gc)
                                                                           1     1           1     1                       1     1            1    
o9 = {- C  + C , - C  + 2C  + C , - C  + C , - C  + C , - C  + 2C  + C , - -C  + -C  + C , - -C  + -C  + C , - C  + C  , - -C  + -C  + C  , - -C  +
         1    2     0     1    3     1    4     1    5     0     1    6    2 0   2 7    8    2 0   2 7    9     7    10    2 0   2 7    11    2 0  
     -----------------------------------------------------------------------------------------------------------------------------------------------
     1            1     1             1     1
     -C  + C  , - -C  + -C   + C  , - -C  + -C   + C  }
     2 7    12    2 0   2 13    14    2 0   2 13    15

o9 : List

```
</details>

### References