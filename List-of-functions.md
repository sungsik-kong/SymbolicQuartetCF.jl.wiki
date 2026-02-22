## **`network_expectedCF_formulas`**
```
network_expectedCF_formulas(net::HybridNetwork;
                            showprogressbar=false,
                            inheritancecorrelation=0,
                            symbolic=false,
                            reindex=true)
```
This is the main function of **symCF**. This function iterates over *all* quartets of taxa in `net` and
generates the symbolic and numerical formulas that compute **expected quartet concordance factors (CFs)** 
under the **Network Multispecies Coalescent** model.

#### Mandatory argument
- `net::HybridNetwork`  
  A rooted/unrooted phylogenetic network (parsed in *HybridNetwork* object) with all numerical parameters ---edge lengths and inheritance probabilities--- specified.

#### Keyword Arguments
- `showprogressbar::Bool=false`  
  Whether to print progress while computing CFs.

- `inheritancecorrelation::Float64=0`  
  The inheritance correlation parameter ρ. Must be in `[0,1]`.

- `symbolic::Bool=false`  
  Returns numerical expressions for each CF. If `true`, returns symbolic expressions.  

- `reindex::Bool=true`
  A boolean flag (default = `true`) that reindexes the edge numbers consecutively.   
***

## **`export_symbolic_format`**
```
export_symbolic_format(net, df;
                       inheritancecorrelation=0.0::Float64,
                       filename="symCF_output"::String,
                       csv=true::Bool,
                       macaulay2=false::Bool,
                       matlab=false::Bool,
                       multigraded=false::Bool,
                       singular=false::Bool
                       )
```
#### Description
- Print symbolic CFs to csv file. (default)
- Format symbolic CF formulas for use in Macaulay2, Singular, and/or MATLAB when 
        Booleans `macaulay2`, `matlab`, and/or `singular` are true.  When
        `multigraded` is true, additional Macaulay2 code for implicitization 
        using the MultigradedImplicitization package in Macaulay2 is written.
***

## **`export_csv`**
``` 
export_csv(df; 
           filename="symCF_output"::String)
```
#### Description
- Print symbolic CFs to csv file. 
***


## **`read_topology_rand`**
```
read_topology_rand(net; 
                   scaleparameter::Float64=1.0, 
                   decimalpoints::Integer=dpoints)
```
Assigns randomized edge lengths and inheritance probabilities to a phylogenetic network.
This function must be called before `network_expectedCF_formulas()` if the user desires
symbolic quartet CF formulas for a topological network.

#### Description
The input can be provided either as:
- a `PhyloNetworks.HybridNetwork` object, or
- a Newick/Extended Newick string (which will be imported into a `PhyloNetworks.HybridNetwork`).

The function assumes a **binary network** and produces a **non-ultrametric network** with dummy parameters
that are suitable for testing or downstream processing, but not meant to represent realistic biological values.

##### Edge lengths
- Each edge length is assigned as: `round(scaleparameter * rand(), digits=decimalpoints)`
- By default, all edge lengths < scaleparameter.

##### Inheritance probabilities (gamma values)
- For each hybrid node, two incoming edges are expected.
- One edge is assigned a gamma value sampled uniformly from: `Uniform(1/nedge, 0.499)` where nedge is the number of edges in the network.
- The other incoming edge is assigned the complementary probability: `1 - gamma`. Values are rounded to the specified number of decimalpoints.

#### Mandatory Argument
- `net` 
  A PhyloNetworks.HybridNetwork object or a Newick/Extended Newick string.

#### Keyword Arguments
- `scaleparameter::Float64=1.0`
  Multiplier applied to generated edge lengths.
- `decimalpoints::Integer=dpoints`
  Number of decimal places for rounding (defaults to global dpoints).

#### Returns
- A `PhyloNetworks.HybridNetwork` object with randomized edge lengths and inheritance probabilities.

#### Notes
- This function will throw an error if any hybrid node does not have exactly two incoming edges.
- The parameters generated are arbitrary placeholders and should not be interpreted as biologically realistic.
***


## **`reindex_edges`**
```
reindex_edges(net::HybridNetwork)
```

Re-index edge numbers of a `HybridNetwork`.  Useful for plotting the network
and/or for symbolic output.

#### Description
Internal tree edge numbers altered to begin from 1, 
hybrid edges begin from (total number of edges - number of leaves), 
and terminal edges begin from the total number of edges in descending order.

#### Arguments
- `net`: A `HybridNetwork` object.

#### Returns
- `net`: An updated `HybridNetwork` object with internal edges numbered 1, 2, etc.
***

## **`make_edge_label`**
```
make_edge_label(net::HybridNetwork; 
                showAllEdgeLabels::Bool=false,
                reindex::Bool=true)
```
Generates a DataFrame mapping edge numbers to their symbolic labels.

#### Description
This function creates a label for each edge of a `HybridNetwork` in the format `"te"`, where `e` is a number 
associated with the edge.   By default, labels are only assigned to **non-terminal edges** 
(i.e., edges that do not end at leaf nodes).  
The DataFrame returned is used as input for PhyloPlots' option `edgelabel=`. 
Setting `showAllEdgeLabels=true` includes labels for terminal edges as well.
This function is only used for pretty plotting of the network with PhyloPlots
and should be used typically after `reindex_edges()` (see above).

#### Mandatory Argument
- `net`: A `HybridNetwork` object.

#### Keyword Argument
- `showAllEdgeLabels`: A boolean flag (default = `false`).  
   - `false`: Excludes terminal edges, hybrid edges with one leaf descendant, and
              edges incident to the root if one of these edges is terminal.
   - `true`: Includes all edges.  

- `reindex` : A boolean flag (default = `true`) that reindexes the edge numbers consecutively.   

#### Returns
- A `DataFrame` with columns:
  - `number`: Edge numbers.
  - `label`: Corresponding symbolic labels (`"t1, γ = g1"`).
***

## **`clean_labels`**
```
clean_labels(df::DataFrame)
```

#### Description
Strip braces and underscores from symbolic labels. Can be used in for pretty formatting of output.

#### Arguments
- `df` a `DataFrame` with the symbolic CFs stored in a column called CF.

#### Returns

- `df_new` a new DataFrame with the new clean labels. The original df is not changed.
