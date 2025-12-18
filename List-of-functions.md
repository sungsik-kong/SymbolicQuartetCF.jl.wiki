## **`network_expectedCF_formulas`**

    network_expectedCF_formulas(net::HybridNetwork;
                                showprogressbar=false,
                                inheritancecorrelation=0,
                                symbolic=false)

This is the main function of **symCF**. This function iterates over *all* quartets of taxa in `net` and
generates the symbolic and numerical formulas that compute **expected quartet concordance factors (CFs)** 
under the **network multispecies coalescent**.

#### Mandatory argument
- `net::HybridNetwork`  
  A rooted/unrooted phylogenetic network (parsed in *HybridNetwork* object) with all parameters (edge lengths and inheritance probabilities).

#### Keyword Arguments
- `showprogressbar::Bool=false`  
  Whether to print progress while computing CFs.

- `inheritancecorrelation::Float64=0`  
  The inheritance correlation parameter ρ. Must be in `[0,1]`.

- `symbolic::Bool=false`  
  Returns numerical expressions for each CF. If `true`, returns symbolic expressions.  

***

## **`export_symbolic_format`**

***

## **`export_csv`**

***

## **`make_edge_label`**

***

## **`read_topology_rand`**

    read_topology_rand(net; 
                        scaleparameter::Float64=1.0, 
                        decimalpoints::Integer=dpoints)

Assigns randomized edge lengths and inheritance probabilities to a phylogenetic network.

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
