## dijkstra.ipynb and layer_counting.py

<img src="output-plots/dijkstra/ce_10-small3.gif" alt="alt text" width="500">

We make a Delaunay triangulation mesh across all ARCOS coordinates, trim the graph down to cells who participated in a cluster event, and run an unweighted Dijkstra search to count all graph edges as neighbor distance from your "core cells". This counts the "wave reach" or "layers" of cells traversed by the cluster event. This is appended as a "layer" column on the ARCOS dataframe, assigned to every xyt coordinate that participated in a CE.

0. At the beginning:
    - Join the `'cl_id'` column from `df_ce_filt` to the full raw arcos dataframe (`df_arcos_data`) so that we can work with one all-purpose object for the whole analysis. This provides `cl_id` only for points which passed the eps, min neighbors, duration thresholds from the earlier ARCOS run.
    - Run the triangulation for just one frame
    - Run `plot_tri` just to see the track ids on that frame, so you can choose which track ids to plot later. This is optional as you could choose to blindly set the first t of every CE as the core cells instead.

1. Feed it the full raw arcos dataframe (`df_arcos_data`). The relevant columns are: 't', 'x', 'y', 'track_id', 'cnr.bin', optionally 'cl_id'. You also have to provide a `picked_track` which is a list of track ids that you define as your core cells.
2. For loop - subset one t, only one frame at a time: `df_arcos_frame`
3. Preprocessing in `dijkstra_per_frame()`:
    - Runs Scipy `Delaunay()` on ALL xy arcos coordinates in the image to create a triangulation mesh. This is the input graph needed to run Dijkstra. This also produces a new `vertex_id` column which is arbitrarily assigned with each triangulation for every frame. It needs to be done on ALL cells, if you just run it on cells belonging to the cluster then the mesh will be all messed up
    - We also get `tri.vertex_neighbor_vertices` which provides the graph in a compressed format, `indptr` marks where each vertexes neighbors begin and end, `indices` stores the neighboring vertex numbers. Ex. the neighbors of vertex 'i' are `indices[indptr[i]:indptr[i+1]]`. So it's a neighbors matrix for each point, aka the "adjacency matrix"
    - Convert our "adjacency matrix" into some `csr_matrix` object which Scipy dijkstra accepts. The adjacency matrix will now be named `adj`.
    - Trimming `adj` prior to the Dijkstra search is important. Omit giga-long edges like at the borders of the image (>`max_dist`, which you need to guess on your own with a scale bar)
    - If `ce_only=True` (recommended), omit from the matrix any points which do not have `cl_id` belonging to the user-defined `picked_cl_id`. So Dijkstra will not see those in the graph at all, only cells which had participated in the CE at some point. But basically it checks the arcos df for any point who ever participated in the `cl_id`, gets their `track_id`, and gets the coordinates of those ids at that `t`.
        - NOTE: this means that it will search everyone who ever belonged to the event, even if they are off
        - NOTE: if the cells turn off in such a way that it breaks off part of the graph and some cells are no longer reachable by an edge, dijkstra will not see them and will not count them. To try to prevent this, this is why I have it counting all cells who ever belonged to the event even if they turned off. But it is still a potential problem

        Hypothetical example at the tail end of a CE (where if we didn't use the full graph, we would lose some real data of cells cut off by an intermediate cell that turned off):

        <img src="output-plots/dijkstra/edgecase-1.png" alt="alt text" width="500">

        - If `discard_nonbin=True` and `return_core=True` (recommended), it will remove any nonbinarized cells from the results. Returning the core means that it will include the core cells, even if they were off at that time. They are assigned a `cnr.bin=NaN`. `plot_tri()` will find any cells with NaN binarization and mark these with a ring, so that you can continue to visualize the core cells even if they have turned off.
        
4. Actually running Scipy `dijkstra()` in `dijkstra_per_frame()`:
    - Pass in the triangulation mesh and point cloud as our graph. Create a set of all "unvisited" nodes
    - Each edge in the triangulation will be assigned a distance / weight = 1, so this purely counts number of edges traversed, not real distance.
    - Our "start" nodes will be the core cells / first cells of the cluster
    - Assign each node a distance from one of the "start" nodes. Start nodes = 0, all other nodes = inf (unreachable)
    - Pick a "current" node: the one with the smallest finite distance, ex. one of our starting nodes. Consider each of its unvisited neighbors. Add the total distance +1 per edge away that it is
    - Conclude that a node is finished and can be omitted from our search, if we have exhausted all of the edges between it to its neighbors
    - Repeat for all the other unvisited nodes. We will naturally re-calculate distances multiple times to nodes that have multiple neighbors, but we just keep the cumulative distance that is the shortest.
    - We can also decide `n_layers` to omit further searching beyond nodes which have already hit a maximum n distance, which saves time
    - Uses "priority queue" or something
    - https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.csgraph.dijkstra.html
5. Anyway the gist is that each arcos point will be assigned a "layer" count, indicating its distance in edges traversed. This gets neatly joined into the original `df_arcos_frame` along the `vertex_id`. So the final output object is `tri` which is the full triangulation on all xy points, and `tri_df` which is `df_arcos_frame` with a new `'layer'` column attached. Note that this outputs a small arcos df for just one frame. At the end of the notebook there are functions that can run it across all frames and all CEs.
6. Output: you can take `tri_df['layer'].max()` for each t to get the "wave reach" at that t

`layer_counting.py` contains three functions:
- `plot_tri`: main function for plotting the color coded layers, it can also be used to plot just the mesh without layers
- `dijkstra_per_frame`: run graph trimming and Dijkstra search for a single t. If you don't provide it a `tri_objs` tuple containing `(tri, indptr, indices)` then it will calculate the triangulation itself. Creating `tri_objs` for all frames at the beginning, and passing this to the function, is recommended when doing high-throughput processing so that the entire mesh doesn't need to be recalculated for every CE.
- `plot_adj`: given the `adj` matrix returned by `dijkstra_per_frame`, it will plot yellow lines showing you the actual search graph used by Dijkstra. It is useful for figuring out how to trim `adj` and visualize edge cases.

### Questions / todos:
1. For most real CEs I am starting with the first t and defining that as my core cells, but ARCOS binarization is a little too strict and most times there are too many cells appearing in the first t. By eye, you can tell before ARCOS detects it that a few cells actually begin to binarize a little. 
    - Could be fixed by re-running ARCOS with a lower binarization threshold??
2. For very far-traversing waves (long linear sim) I am arbitrarily counting a huge number of layers (n_layers=40) but this means that dijkstra will be inefficiently counting basically the entire graph of the entire CE, even if the CE begins very small. This may waste time, for example if we have a huge wave that traverses literally the entire well, and all cells had participated in that CE at some point. 
    - Maybe could somehow guess the appropriate n_layers at the very beginning? 
        1. find which t does the CE have the most points? -> 
        2. graph the CE at its largest extent -> 
        3. run an unrestricted dijkstra search once just to estimate how far it goes -> 
        4. properly run dijkstra on all frames with an n_layers based on that estimate. maybe add +3 layers or something just to make sure we are safe
3. Same edge case mentioned in step 3 above: if the cells turn off in such a way that it breaks off part of the graph and some cells are no longer reachable by an edge, dijkstra will not see them and will not count them. To prevent this, this is why I have it counting all cells who ever belonged to the event even if they turned off. Although it is probably rare, this could still naturally happen due to mitosis, death, or highly motile cells?

![alt text](output-plots/dijkstra/flowchart-1.jpg)

## sim-clusters.ipynb

<img src="output-plots/sim-clusters/sim-linear_3x10.gif" alt="alt text" width="500">
<img src="output-plots/sim-clusters/sim-radial_15x15-4.gif" alt="alt text" width="500">

Part 1 simulates a linear wave moving left to right. Part 2 simulates a radial wave expanding from some pre-defined "wave_origins" cell coordinates and pauses after some real distance radius is travelled.

### Questions / todos:
1. Add the ability to pause the binarized wave instead of going across the whole well, to the sim-linear part
2. Create small disordered graphs that appear like the triangulated way in which cells naturally appear, rather than straight grids
3. Replicate the observed edge cases in simulated data by manually adding dummy cells

## arcos-pipeline
`arcos-pipeline.sh` is repurposed from the ARCOS tutorial notebook. It automatically runs ARCOS on multiple input TIFF stacks as a SLURM array job, saves output CSV files and drag-and-droppables for napari:
- `01-segment.py`: stardist nuclear segmentation
- `02-tracking.py`: runs btrack
- `03-ce-arcos.py`: runs ARCOS, saves the ARCOS dataframe with CE stats
- `04-napari-save.py`: saves point cloud CSVs and useful npz like the CNR rings, which can be drag-and-dropped into napari to visualize the results
- `05-plots.py`: saves the plots made in the ARCOS tutorial

### Questions / todos:
1. NOTE: the python scripts were all written for the geminin dataset so it assumes that all TIFF stacks are separated into C1=nuclear, C2=geminin, C3=erk, and tries to read all of these. So it really needs to be rewritten to sort out the name metadata in the bash script instead.
2. Calculate eps before running ce-arcos
