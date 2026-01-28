## Reformatting the formula outputs 

The `DataFrame` object containing all splits and either numerical or symbolic expressions for CFs can be reformatted for subsequent analysis by different programs. The `export_symbolic_format()` function takes as input the `HybridNetwork` and the formula `DataFrame`, and exports them into a `csv` file or reformats them for use in `Macaulay2`, `SINGULAR`, and/or `MATLAB`.  For example:

```@julia
julia> export_symbolic_format(net,df, inheritancecorrelation=0.0, macaulay2=true, multigraded=false, matlab=true, csv=false)
```

This command creates two files in the current working directory: `symCF_output_macaulay2.m2` and `symCF_output_matlab.m`. Note that the `inheritancecorrelation` used in forming the symbolic equations must be provided, unless its value is the default `inheritancecorrelation=0`. Below is a peek of the `Macaulay2` output file:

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

With Macaulay2 installed, the `.m2` file is easily run. This file computes the kernel $I$ of the CF parametrization map, and outputs the dimension of $V(I)$.   For example, in a terminal
```
m2 < symCF_output_macaulay2.m2 > out.txt
```
gives the output which, depending on argument values, might look like:

**!!!!!!!!  AE/IN I think we should only give two CF formulas C1 and C2 if we can.  This is a long block.  !!!!!!!!!!!**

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
Any Gröbner basis computation can be time-consuming and may not terminate. To get a (lower bound on the) dimension of the variety defined by the CF parametrization map, one can instead compute the rank of the Jacobian of the parameterization map at a general point.  A MATLAB script file `symCF_output_matlab.m` to compute this is created when the argument `matlab=true` is selected.  The MATLAB script can do the dimension computation symbolically if the Symbolic Math Toolbox is installed, or numerically otherwise. 

If one is interested in finding some `CF invariants`, elements of the ideal $I$ corresponding to the CF parameterized variety, without computing the full ideal, a Multigraded Implicitization Macaaulay2 package can be used to find generators of bounded degree.
**!!!!!!!!!!!  AE/IN: Is that last sentence true? !!!!!!!!!!!!!**

Setting the argument `multigraded=true` produces a Macaulay2 file with this capability. 

**!!!!!!!!! AE/IN: I think we should delete the next lines.  We want to show what our code does, not the output of running M2.  But I am not totally sure about this one.  !!!!!!!!!!!!!!!!**

For example, this is an output from running a `symCF_output_im.m2` file in `Macaulay2` to find the degree 1 graded piece of the ideal of our CF parametrization:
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