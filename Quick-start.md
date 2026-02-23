Once you have the package installed, your input is a tree or a network in Newick or Extended Newick format. An easy-to-use package for visualizing phylogenies and obtaining their representation in a Newick format is [Phylosketch](https://uni-tuebingen.de/en/fakultaeten/mathematisch-naturwissenschaftliche-fakultaet/fachbereiche/informatik/lehrstuehle/algorithms-in-bioinformatics/software/phylosketch/).

## Input and output
  - **Input**: A tree/network topology (with four or more taxa) in Newick/Extended Newick format, with or without numerical parameters (edge lengths and inheritance probabilities) specified.
  - **Output**: Numerical or symbolic formulas to compute concordance factors (CFs) under the network multispecies coalescent for each quartet topology displayed on the network.   These formulas can also be formatted for use with mathematical software like Macaulay2, Singular, or MATLAB. 

## Main functions

**Preliminary steps**

If the Newick string represents a metric network (that is, with all edge lengths and inheritance probabilities specified), the user can read in the network string using the `readnewick` function from `PhyloNetworks` and proceed directly to computing quartet CF formulas.
```@julia
julia> using SymbolicQuartetCF    
julia> net=readnewick("(((((b:1.942,c:1.712):1.234,#H6:1.747::0.072):1.544)#H2:1.844::0.928,#H2:1.506::0.072):1.229,(((d:1.223,e:1.933):1.246)#H6:1.319::0.928,a:1.221):1.163);")
PhyloNetworks.HybridNetwork, Rooted Network
14 edges
13 nodes: 5 tips, 2 hybrid nodes, 6 internal tree nodes.
tip labels: b, c, d, e, ...
(((((b:1.942,c:1.712):1.234,#H6:1.747::0.072):1.544)#H2:1.844::0.928,#H2:1.506::0.072):1.229,(((d:1.223,e:1.933):1.246)#H6:1.319::0.928,a:1.221):1.163);
```
If the Newick string argument is for a topological network (i.e., no numerical parameters specified), then the user **must** generate random numerical parameters before computing quartet CFs.  This can be done using the function `read_topology_rand()`.  This function reads an extended Newick string and assigns random edge lengths and inheritance probabilities to edges. These branch lengths and inheritance parameters have no meaning, and will be replaced by variables when symbolic CF formulas are computed.  For example:
```@julia
julia> using SymbolicQuartetCF    
julia> net=read_topology_rand("(((((b,c),((d,e))#H6))#H2,#H2),(#H6,a));")
PhyloNetworks.HybridNetwork, Rooted Network
14 edges
13 nodes: 5 tips, 2 hybrid nodes, 6 internal tree nodes.
tip labels: b, c, d, e, ...
(((((b:1.847,c:1.694):1.139,((d:1.849,e:1.583):1.092)#H6:1.666::0.699):1.433)#H2:1.603::0.699,#H2:1.871::0.301):1.323,(a:1.502,#H6:1.774::0.301):1.589);
```

## Formulas for expected quartet CFs
The function `network_expectedCF_formulas()` is the core function that produces all $3\binom{n}{4}$ quartet CF formulas, three for each of the $\binom{n}{4}$ quartets in the n-taxon network argument. There are four arguments:

- Mandatory argument
  - `network`: A phylogenetic network in PhyloNetworks.HybridNetwork format. All parameters should be specified.
 
- Optional arguments
  - `showprogressbar` (default `false`): If true, displays a progress bar for quartet calculations.
  - `inheritancecorrelation` (default `0.0`): Correlation between inheritance probabilities at hybrid nodes (must be between 0 and 1).
  - `symbolic` (default `false`): If true, computes CFs as symbolic expressions.

- Returns:
  - `quartet`: Array of QuartetT objects containing quartet indices, taxa, and CFs (numerical or symbolic).
  - `taxa`: Sorted list of taxon names from the network.
  - `formula`: A two-column DataFrame where the first column is the split and the second column is the CF formula for the corresponding split.

Below is an example.  Of course, the numerical values will vary since edge lengths were generated at random.

```@julia
julia> quartet,taxa,df=network_expectedCF_formulas(net)
(PhyloNetworks.QuartetT{StaticArraysCore.MVector{3, Float64}}[4-taxon set number 1; taxon numbers: 1,2,3,4
data: [0.07483779872269311, 0.07483779872269311, 0.8503244025546137], 4-taxon set number 2; taxon numbers: 1,2,3,5
data: [0.07483779872269311, 0.07483779872269311, 0.8503244025546137], 4-taxon set number 3; taxon numbers: 1,2,4,5
data: [0.8350294630746372, 0.08248526846268134, 0.08248526846268134], 4-taxon set number 4; taxon numbers: 1,3,4,5
data: [0.8350294630746372, 0.08248526846268134, 0.08248526846268134], 4-taxon set number 5; taxon numbers: 2,3,4,5
data: [0.963238679512374, 0.018380660243813046, 0.018380660243813046]], ["a", "b", "c", "d", "e"], 15×2 DataFrame
 Row │ Split   CF
     │ String  String
─────┼───────────────────────────────────────────
   1 │ ab|cd   ((exp(-1.1389348144)/3)*0.699174…
   2 │ ac|bd   ((exp(-1.1389348144)/3)*0.699174…
   3 │ ad|bc   ((1-2*exp(-1.1389348144)/3)*0.69…
   4 │ ab|ce   ((exp(-1.1389348144)/3)*0.699174…
   5 │ ac|be   ((exp(-1.1389348144)/3)*0.699174…
   6 │ ae|bc   ((1-2*exp(-1.1389348144)/3)*0.69…
   7 │ ab|de   ((1-exp(-1.0917163243))+(((exp(-…
   8 │ ad|be   ((((exp(-1.0917163243)*0.6991747…
   9 │ ae|bd   ((((exp(-1.0917163243)*0.6991747…
  10 │ ac|de   ((1-exp(-1.0917163243))+(((exp(-…
  11 │ ad|ce   ((((exp(-1.0917163243)*0.6991747…
  12 │ ae|cd   ((((exp(-1.0917163243)*0.6991747…
  13 │ bc|de   ((1-exp(-1.0917163243))+(((exp(-…
  14 │ bd|ce   ((((exp(-1.0917163243)*0.6991747…
  15 │ be|cd   ((((exp(-1.0917163243)*0.6991747…)
```
This main function produces numerical CF values for a metric network by default.  Setting the optional argument `symbolic=true` returns the set of symbolic equations.

```@julia
julia> quartet,taxa,df=network_expectedCF_formulas(net,symbolic=true)
(PhyloNetworks.QuartetT{StaticArraysCore.MVector{3, Float64}}[4-taxon set number 1; taxon numbers: 1,2,3,4
data: [0.07483779872269311, 0.07483779872269311, 0.8503244025546137], 4-taxon set number 2; taxon numbers: 1,2,3,5
data: [0.07483779872269311, 0.07483779872269311, 0.8503244025546137], 4-taxon set number 3; taxon numbers: 1,2,4,5
data: [0.8350294630746372, 0.08248526846268134, 0.08248526846268134], 4-taxon set number 4; taxon numbers: 1,3,4,5
data: [0.8350294630746372, 0.08248526846268134, 0.08248526846268134], 4-taxon set number 5; taxon numbers: 2,3,4,5
data: [0.963238679512374, 0.018380660243813046, 0.018380660243813046]], ["a", "b", "c", "d", "e"], 15×2 DataFrame
 Row │ Split   CF
     │ String  String
─────┼───────────────────────────────────────────
   1 │ ab|cd   ((exp(-t_{1})/3)*g_{1}+((((exp(-…
   2 │ ac|bd   ((exp(-t_{1})/3)*g_{1}+((((exp(-…
   3 │ ad|bc   ((1-2*exp(-t_{1})/3)*g_{1}+((1-e…
   4 │ ab|ce   ((exp(-t_{1})/3)*g_{1}+((((exp(-…
   5 │ ac|be   ((exp(-t_{1})/3)*g_{1}+((((exp(-…
   6 │ ae|bc   ((1-2*exp(-t_{1})/3)*g_{1}+((1-e…
   7 │ ab|de   ((1-exp(-t_{2}))+(((exp(-t_{2})*…
   8 │ ad|be   ((((exp(-t_{2})*g_{1})*(g_{1}*(1…
   9 │ ae|bd   ((((exp(-t_{2})*g_{1})*(g_{1}*(1…
  10 │ ac|de   ((1-exp(-t_{2}))+(((exp(-t_{2})*…
  11 │ ad|ce   ((((exp(-t_{2})*g_{1})*(g_{1}*(1…
  12 │ ae|cd   ((((exp(-t_{2})*g_{1})*(g_{1}*(1…
  13 │ bc|de   ((1-exp(-t_{2}))+(((exp(-t_{2})*…
  14 │ bd|ce   ((((exp(-t_{2})*g_{1})*(g_{1}*(1…
  15 │ be|cd   ((((exp(-t_{2})*g_{1})*(g_{1}*(1…)
```

### Visualizing the network topology with symbolic names
Since symbolic variable names are generated internally, it is difficult to know which edge name (e.g., t_{1}) corresponds to which particular edge in an input network. By combining the function `make_edge_label` and the Julia package `PhyloPlots`, we can visualize the edge name labels on a topology.  When the optional argument `showAllEdgeLabels=false` terminal edge labels are not displayed, since they are not used in quartet CF computations. 

_**Caution:**_  Typically when a Newick string is read and a `HybridNetwork` structure `net` is created, the internal edges of `net` are not numbered consecutively starting from 1.  However, for downstream analyses using Macaulay2, Singular, or MATLAB, it is desirable to number these internal edges consecutively starting from 1, since these edge numbers are converted to symbolic variables `t1`, `t2`, etc. for use with these software packages.  Before plotting then, the function `reindex_edges()` should be called, returning a new `HybridNetwork` with its internal edges numbered 1, 2, ... etc.

For example, the next command creates a new `HybridNetwork` called `ntwk`, identical to `net` but with its internal edges renumbered.  The original network `net` is not changed.
```@julia
julia> ntwk = reindex_edges(net)
```
Now we generate a DataFrame with the (reindexed) edge label names, and then plot.  For example,
```@julia
julia> using PhyloPlots
julia> el=make_edge_label(ntwk, showAllEdgeLabels=false)    # using ntwk here
9×2 DataFrame
 Row │ number  label
     │ Int64   String
─────┼──────────────────────────
   1 │      1  t1
   2 │      2  t2
   3 │      9  t9, γ = g1
   4 │      3  t3
   5 │      8  t8, γ = g2
   6 │      7  t7, 1-γ = 1 - g2
   7 │      4  t4
   8 │      6  t6, 1-γ = 1 - g1
   9 │      5  t5

julia> plot(ntwk,edgelabel=el)                              # plot using ntwk here
```

<img width="500" alt="fig_ntwk_with_labels" src="https://github.com/user-attachments/assets/9e8bb940-dda4-49da-928f-272b0fe3e608" />

### Cleaning up labels ###

A simple utility function `clean_labels` is included to remove underscores and braces for pretty printing of symbolic CF output.  For example, the code below shows the symbolic quartet CF formulas in a more readable format.
```@julia
julia> df_clean = clean_labels(df)
15×2 DataFrame
 Row │ Split   CF                                
     │ String  String                            
─────┼───────────────────────────────────────────
   1 │ ab|cd   ((exp(-t1)/3)*g1+((((exp(-t3-t1)…
   2 │ ac|bd   ((exp(-t1)/3)*g1+((((exp(-t3-t1)…
   3 │ ad|bc   ((1-2*exp(-t1)/3)*g1+((1-exp(-t3…
   4 │ ab|ce   ((exp(-t1)/3)*g1+((((exp(-t3-t1)…
   5 │ ac|be   ((exp(-t1)/3)*g1+((((exp(-t3-t1)…
   6 │ ae|bc   ((1-2*exp(-t1)/3)*g1+((1-exp(-t3…
   7 │ ab|de   ((1-exp(-t2))+(((exp(-t2)*g1)*(g…
   8 │ ad|be   ((((exp(-t2)*g1)*(g1*(1-rho)+rho…
   9 │ ae|bd   ((((exp(-t2)*g1)*(g1*(1-rho)+rho…
  10 │ ac|de   ((1-exp(-t2))+(((exp(-t2)*g1)*(g…
  11 │ ad|ce   ((((exp(-t2)*g1)*(g1*(1-rho)+rho…
  12 │ ae|cd   ((((exp(-t2)*g1)*(g1*(1-rho)+rho…
  13 │ bc|de   ((1-exp(-t2))+(((exp(-t2)*g1)*(g…
  14 │ bd|ce   ((((exp(-t2)*g1)*(g1*(1-rho)+rho…
  15 │ be|cd   ((((exp(-t2)*g1)*(g1*(1-rho)+rho…
```
