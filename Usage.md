## Reformatting the formula outputs 

Finally, the dataframe containing all splits and either numerical or symbolic equations can be reformatted for subsequent analysis using different programs. The `export_symbolic_format()` function takes the input network and the formula dataframe as input and can export them into a `csv` file or reformat them for use in `Macaulay2`, `SINGULAR`, and `Matlab`. For example,

```@julia
julia> export_symbolic_format(net,df, inheritancecorrelation=0.0, macaulay2=true, multigraded=false, matlab=true, csv=false)
```

will create two new files in the working folder: `symCF_output_macaulay2.m2` and `symCF_output_matlab.m`. Note that the `inheritancecorrelation` used in forming the symbolic equations must be provided; otherwise, it will assume the `inheritancecorrelation=0` by default. Below shows a peek of the `Macaulay2` output file:

```
R = QQ[R1,R2,X10,X11,X13,X14,X3,X6,X7,X8,X9,C_1..C_15]
I = ideal(
(((X3)/3)*R1+(((((X8*X3)*R2)*(R2*(1-0.0)+0.0))*(((X14*X11*X9)/3)))+((((X8*X3)*(1-R2))*R2*(1-0.0))*(((X14*X11)/3)+((X14*X11)/3)))+((((X8*X3)*(1-R2))*((1-R2)*(1-0.0)+0.0))*(((X14*X11*X10)/3))))*(1-R1))-C_1,
(((X3)/3)*R1+(((((X8*X3)*R2)*(R2*(1-0.0)+0.0))*(((X14*X11*X9)/3)))+((((X8*X3)*(1-R2))*R2*(1-0.0))*(((X14*X11)/3)+((X14*X11)/3)))+((((X8*X3)*(1-R2))*((1-R2)*(1-0.0)+0.0))*(((X14*X11*X10)/3))))*(1-R1))-C_2,
((1-2*(X3)/3)*R1+((1-(X8*X3))+((((X8*X3)*R2)*(R2*(1-0.0)+0.0))*((1-2*(X14*X11*X9)/3)))+((((X8*X3)*(1-R2))*R2*(1-0.0))*((1-2*(X14*X11)/3)+(1-2*(X14*X11)/3)))+((((X8*X3)*(1-R2))*((1-R2)*(1-0.0)+0.0))*((1-2*(X14*X11*X10)/3))))*(1-R1))-C_3,
.
.
.
```

On your terminal (if you have Macaulay2 installed), you can run the `.m2` output using a line similar to the one below. This computes the kernel $I$ of our CF parametrization and outputs the dimension of $I$ (which is the dimension of the variety defined by our CF parametrization). 
```
m2 < symCF_output_macaulay2.m2 > out.txt
```
This will give the output (depending on how it was run):
```
Macaulay2, version 1.25.06
Type help to see useful commands 
i1 : Macaulay2, version 1.25.06

Type help to see useful commands 
i1 : R = QQ[G1,G2,X10,X11,X13,X14,X3,X6,X7,X8,X9,C_1..C_15]
o1 =  R
o1 :  PolynomialRing 
i2 : I = ideal(
(((X3)/3)*G1+(((((X8*X3)*G2)*(G2*(1-(0/1))+(0/1)))*(((X14*X11*X9)/3)))+((((X8*X3)*(1-G2))*G2*(1-(0/1)))*(((X14*X11)/3)+((X14*X11)/3)))+((((X8*X3)*(1-G2))*((1-G2)*(1-(0/1))+(0/1)))*(((X14*X11*X10)/3))))*(1-G1))-C_1,
(((X3)/3)*G1+(((((X8*X3)*G2)*(G2*(1-(0/1))+(0/1)))*(((X14*X11*X9)/3)))+((((X8*X3)*(1-G2))*G2*(1-(0/1)))*(((X14*X11)/3)+((X14*X11)/3)))+((((X8*X3)*(1-G2))*((1-G2)*(1-(0/1))+(0/1)))*(((X14*X11*X10)/3))))*(1-G1))-C_2,
((1-2*(X3)/3)*G1+((1-(X8*X3))+((((X8*X3)*G2)*(G2*(1-(0/1))+(0/1)))*((1-2*(X14*X11*X9)/3)))+((((X8*X3)*(1-G2))*G2*(1-(0/1)))*((1-2*(X14*X11)/3)+(1-2*(X14*X11)/3)))+((((X8*X3)*(1-G2))*((1-G2)*(1-(0/1))+(0/1)))*((1-2*(X14*X11*X10)/3))))*(1-G1))-C_3,
(((X3)/3)*G1+(((((X8*X3)*G2)*(G2*(1-(0/1))+(0/1)))*(((X14*X11*X9)/3)))+((((X8*X3)*(1-G2))*G2*(1-(0/1)))*(((X14*X11)/3)+((X14*X11)/3)))+((((X8*X3)*(1-G2))*((1-G2)*(1-(0/1))+(0/1)))*(((X14*X11*X10)/3))))*(1-G1))-C_4,
.
.
.
o2 :  Ideal of R
i3 : G = eliminate (I, {G1,G2,X10,X11,X13,X14,X3,X6,X7,X8,X9})
i4 : S = QQ[C_1..C_15]
i5 : J = sub(G,S)
o5 :  Ideal of S
i6 : dim J
o6 =  3
```
The computation above uses Gröbner basis methods and may take a very long time to complete as the number of CFs increases. To get the dimension of the variety defined by our parametrization without computing the kernel of the map, we may use numerical methods described in [1]. This method is specialized to our problem and is what the MATLAB output `symCF_output_matlab.m` does. One can run the MATLAB script in MATLAB (with the Symbolic Math Toolbox installed). This gives a faster way to compute the dimension of our variety.

If one is interested in finding some invariants (generators of the kernel of the CF parametrizations) of the variety defined by our CF parametrizations without using a Gröbner basis approach, Cummings and Hollering have a publication on how to use the Macaulay2 package Multigraded Implicitization [2] to find graded generators of the kernel of a polynomial parametrization. The Macaulay2 file `symCF_output_im.m2`, which is obtained by setting the `multigraded=` option in the `export_symbolic_format` function to `true`, helps achieve this for the specified network. For example, this is an output from running a `symCF_output_im.m2` file in `Macaulay2` to find the degree 1 graded piece of the ideal of our CF parametrization:
```
o1 = MultigradedImplicitization
o1 : Package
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

### References
[1] Hauenstein, J. D., & Sommese, A. J. (2010). Witness sets of projections. _Applied Mathematics and Computation, 217(7)_, 3349-3354.  
[2] Cummings, J., & Hollering, B. (2023). Computing Implicitizations of Multi-Graded Polynomial Maps. _arXiv preprint arXiv:2311.07678_.