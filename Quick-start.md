Once you have the package installed, your input is a tree or a network in Newick or Extended Newick format. An easy-to-use package for visualizing phylogenies and obtaining their representation in a Newick format is [Phylosketch](https://uni-tuebingen.de/en/fakultaeten/mathematisch-naturwissenschaftliche-fakultaet/fachbereiche/informatik/lehrstuehle/algorithms-in-bioinformatics/software/phylosketch/).

## Input and output
  - **Input**: A tree/network topology (with four or more taxa) in Newick/Extended Newick format, with or without numerical parameters (edge lengths and inheritance probabilities) specified.
  - **Output**: Numerical or symbolic formulas to compute concordance factors (CFs) under the network multispecies coalescent for each quartet topology displayed on the network.   These formulas can also be formatted for use with mathematical software like Macaulay2, Singular, or MATLAB. 

## Main functions

<!-- **!!!!!! SK:   CHECK:  wouldn't it be better to just call read_top_rand() if the Newick is for a top network?? !!!!!!!** 
SK: Add this functionality later? -->


<!-- 
**!!!!!! SK:   CHECK:  Do we need to add `using PhyloNetworks` and `using DataFrames` etc, or are all dependencies loaded with symCF? !!!!!!!**
SK : All dependencies loaded with symCF!
 -->

<!--
**!!!!!! SK:   Read next lines carefully.  I added this preliminary steps paragraph, AND I added "using SymbolicQuartetCF" to the example which I though made it better !!!!!!!!!**
SK : Looks great! Thank you! :D 
-->

**Preliminary steps**

If the Newick string represents a fully parametrized (i.e., edge lengths and inheritance probabilities) topology, the user can read in the topology simply using `readnewick` function from `PhyloNetworks` and proceed to get the formulas.
```@julia
julia> using SymbolicQuartetCF    
julia> net=readnewick("(E:4.402,(D:3.203,((C:0.794,#H1:0.207::0.023):1.33,(A:1.001,(B:0.794)#H1:0.0::0.977):1.123):1.079):1.199);")
PhyloNetworks.HybridNetwork, Rooted Network
11 edges
11 nodes: 5 tips, 1 hybrid nodes, 5 internal tree nodes.
tip labels: E, D, C, A, ...
(e:4.402,(d:3.203,((c:0.794,#H1:0.207::0.023):1.33,(a:1.001,(b:0.794)#H1:0.0::0.977):1.123):1.079):1.199);
```
If the Newick string argument is for a topological network (i.e., no parameters specified), then the user **must** generate random numerical parameters before computing quartet CFs.  This can be done using the function `read_topology_rand()`.  This function reads an extended Newick string  and assigns random edge lengths and inheritance probabilities to edges. These branch lengths and inheritance parameters have no meaning, and will be replaced by variables when symbolic CF formulas are computed.  For example:
```@julia
julia> using SymbolicQuartetCF    
julia> net=read_topology_rand("(((((b,c),((d,e))#H6))#H2,#H2),(a,#H6));")
PhyloNetworks.HybridNetwork, Rooted Network
14 edges
13 nodes: 5 tips, 2 hybrid nodes, 6 internal tree nodes.
tip labels: b, c, d, e, ...
(((((b:0.867,c:0.494):0.342,((d:0.486,e:0.649):0.09)#H6:0.966::0.15):0.306)#H2:0.355::0.16,#H2:0.655::0.84):0.815,(a:0.709,#H6:0.826::0.85):0.038);
```

## Formulas for expected quartet CFs
The function `network_expectedCF_formulas()` is the core function that produces all $\binom{n}{4}$ quartet CF formulas for each quartet on the n-taxon network argument. There are four arguments:

- Mandatory argument
  - `network`: A phylogenetic network in PhyloNetworks.HybridNetwork format. All parameters should be specified.
 
- Optional arguments
  - `showprogressbar` (default `false`): If true, displays a progress bar for quartet calculations.
  - `inheritancecorrelation` (default `0.0`): Correlation between inheritance probabilities at hybrid nodes (must be between 0 and 1).
  - `symbolic` (default `false`): If true, computes CFs as symbolic expressions.

- Returns:
  - `quartet`: Array of QuartetT objects containing quartet indices, taxa, and CFs (numerical or symbolic).
  - `taxa`: Sorted list of taxon names from the network.
  - `formula`: A two-column DataFrame where the first column is the split and the second column is the formula for the corresponding split.

Below is an example.

```@julia
julia> quartet,taxa,df=network_expectedCF_formulas(net)
(PhyloNetworks.QuartetT{StaticArraysCore.MVector{3, Float64}}[4-taxon set number 1; taxon numbers: 1,2,3,4
data: [0.09623522169452775, 0.09623522169452775, 0.8075295566109444], 4-taxon set number 2; taxon numbers: 1,2,3,5
data: [0.09623522169452775, 0.09623522169452775, 0.8075295566109444], 4-taxon set number 3; taxon numbers: 1,2,4,5
data: [0.6270609492230116, 0.1864695253884942, 0.1864695253884942], 4-taxon set number 4; taxon numbers: 1,3,4,5
data: [0.6270609492230116, 0.1864695253884942, 0.1864695253884942], 4-taxon set number 5; taxon numbers: 2,3,4,5
data: [0.8374135700836132, 0.08129321495819346, 0.08129321495819346]], ["a", "b", "c", "d", "e"], 15×2 DataFrame
 Row │ Split   CF                                
     │ String  String                            
─────┼───────────────────────────────────────────
   1 │ ab|cd   ((exp(-0.0049229353)/3)*0.15+(((…
   2 │ ac|bd   ((exp(-0.0049229353)/3)*0.15+(((…
   3 │ ad|bc   ((1-2*exp(-0.0049229353)/3)*0.15…
   4 │ ab|ce   ((exp(-0.0049229353)/3)*0.15+(((…
   5 │ ac|be   ((exp(-0.0049229353)/3)*0.15+(((…
   6 │ ae|bc   ((1-2*exp(-0.0049229353)/3)*0.15…
   7 │ ab|de   ((1-exp(-0.3176448462))+(((exp(-…
   8 │ ad|be   ((((exp(-0.3176448462)*0.15)*(0.…
   9 │ ae|bd   ((((exp(-0.3176448462)*0.15)*(0.…
  10 │ ac|de   ((1-exp(-0.3176448462))+(((exp(-…
  11 │ ad|ce   ((((exp(-0.3176448462)*0.15)*(0.…
  12 │ ae|cd   ((((exp(-0.3176448462)*0.15)*(0.…
  13 │ bc|de   ((1-exp(-0.3176448462))+(((exp(-…
  14 │ bd|ce   ((((exp(-0.3176448462)*0.15)*(0.…
  15 │ be|cd   ((((exp(-0.3176448462)*0.15)*(0.…)
```
Note that this function produces numerical CF values for a metric network by default.  Setting the optional argument `symbolic=true` will produce a set of symbolic equations.

```@julia
julia> quartet,taxa,df=network_expectedCF_formulas(net,symbolic=true)
(PhyloNetworks.QuartetT{StaticArraysCore.MVector{3, Float64}}[4-taxon set number 1; taxon numbers: 1,2,3,4
data: [0.09623522169452775, 0.09623522169452775, 0.8075295566109444], 4-taxon set number 2; taxon numbers: 1,2,3,5
data: [0.09623522169452775, 0.09623522169452775, 0.8075295566109444], 4-taxon set number 3; taxon numbers: 1,2,4,5
data: [0.6270609492230116, 0.1864695253884942, 0.1864695253884942], 4-taxon set number 4; taxon numbers: 1,3,4,5
data: [0.6270609492230116, 0.1864695253884942, 0.1864695253884942], 4-taxon set number 5; taxon numbers: 2,3,4,5
data: [0.8374135700836132, 0.08129321495819346, 0.08129321495819346]], ["a", "b", "c", "d", "e"], 15×2 DataFrame
 Row │ Split   CF                                
     │ String  String                            
─────┼───────────────────────────────────────────
   1 │ ab|cd   ((exp(-t_{3})/3)*r_{1}+((((exp(-…
   2 │ ac|bd   ((exp(-t_{3})/3)*r_{1}+((((exp(-…
   3 │ ad|bc   ((1-2*exp(-t_{3})/3)*r_{1}+((1-e…
   4 │ ab|ce   ((exp(-t_{3})/3)*r_{1}+((((exp(-…
   5 │ ac|be   ((exp(-t_{3})/3)*r_{1}+((((exp(-…
   6 │ ae|bc   ((1-2*exp(-t_{3})/3)*r_{1}+((1-e…
   7 │ ab|de   ((1-exp(-t_{6}))+(((exp(-t_{6})*…
   8 │ ad|be   ((((exp(-t_{6})*r_{1})*(r_{1}*(1…
   9 │ ae|bd   ((((exp(-t_{6})*r_{1})*(r_{1}*(1…
  10 │ ac|de   ((1-exp(-t_{6}))+(((exp(-t_{6})*…
  11 │ ad|ce   ((((exp(-t_{6})*r_{1})*(r_{1}*(1…
  12 │ ae|cd   ((((exp(-t_{6})*r_{1})*(r_{1}*(1…
  13 │ bc|de   ((1-exp(-t_{6}))+(((exp(-t_{6})*…
  14 │ bd|ce   ((((exp(-t_{6})*r_{1})*(r_{1}*(1…
  15 │ be|cd   ((((exp(-t_{6})*r_{1})*(r_{1}*(1…)
```

### Visualizing the network topology with symbolic names
Since symbolic variable names are generated internally, it is difficult to know which edge name (e.g., t_{1}) corresponds to which particular edge in the input network. By combining the function `make_edge_label` and the Julia package `PhyloPlots`, we can visualize the edge names on a topology. Setting an optional argument `showTerminalEdgeLabels=false` does not label terminal edges since they are not used in quartet CF computations. An example workflow is demonstrated below.

```@julia
julia> el=make_edge_label(net, showAllEdgeLabels=false)
9×2 DataFrame
 Row │ number  label  
     │ Int64   String 
─────┼────────────────
   1 │      3  t3
   2 │      6  t6
   3 │      7  t7, γ = g1
   4 │      8  t8
   5 │      9  t9, γ = g2
   6 │     10  t10, 1-γ = 1 - g2
   7 │     11  t11
   8 │     13  t13, 1-γ = 1 - g1
   9 │     14  t14

julia> using PhyloPlots
julia> plot(net,edgelabel=el)
```


<img width="964" height="896" alt="PlotExample" src="https://github.com/user-attachments/assets/fb8ef4bd-28e0-4211-b4db-4c34ad401fa3" />

