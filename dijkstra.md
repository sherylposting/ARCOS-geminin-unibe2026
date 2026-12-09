0. At the beginning:
    - Join the `'cl_id'` column from `df_ce_filt` to the full raw arcos dataframe (`df_arcos_data`) so that we can work with one all-purpose object for the whole analysis. This provides `cl_id` only for points which passed the eps, min neighbors, duration thresholds from the earlier ARCOS run.
    - Run the triangulation for just one frame
    - Run `plot_tri` just to see the track ids on that frame, so you can choose which track ids to plot later

1. Feed it the full raw arcos dataframe (`df_arcos_data`). The relevant columns are: t, xy coordinates, track_id,
2. For loop - subset one t, only one frame at a time: `df_arcos_frame`
3. Preprocesing in `dijkstra_per_frame()`:
    - Runs Scipy `Delaunay()` on ALL xy arcos coordinates in the image to create a triangulation mesh. This is the input graph needed to run Dijkstra. This also produces a new `vertex_id` column which is arbitrarily assigned with each triangulation for every frame. It needs to be done on ALL cells, if you just run it on cells belonging to the cluster then the mesh will be all messed up
    - We also get `tri.vertex_neighbor_vertices` which provides the graph in a compressed format, `indptr` marks where each vertexes neighbors begin and end, `indices` stores the neighboring vertex numbers. Ex. the neighbors of vertex 'i' are `indices[indptr[i]:indptr[i+1]]`. So it's a neighbors matrix for each point, aka the adjacency matrix
    - Convert that into our adjacency matrix `adj`, which is some `csr_matrix` object which Scipy dijkstra accepts.
    - Omit giga-long edges like at the borders of the image (>`max_dist`)
    - If `ce_only=True`, omit from the matrix any points which do not have `cl_id` belonging to the user-defined `picked_cl_id`. So Dijkstra will not see those in the graph at all, only cells which had participated in the `cl_id` at some point. But basically it sees the whole graph of any point who participated in the `cl_id`, and gets their coordinates at that `t`. This also naturally restricts it to binarized cells only.
        - NOTE: this means that it will search everyone who ever belonged to the event, even if they are off
        - NOTE: if the cells turn off in such a way that it breaks off part of the graph and some cells are no longer reachable by an edge, dijkstra will not see them and will not count them. To prevent this, this is why I have it counting all cells who ever belonged to the event even if they turned off

        Hypothetical example at the tail end of a CE:
        ![alt text](output-plots/dijkstra/edgecase-1.png)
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
5. Anyway the gist is that each arcos point will be assigned a "layer" count, indicating its distance in n-neighbors traversed. This gets neatly joined into the original `df_arcos_frame` along the `vertex_id`. So the final output object is `tri` which is the full triangulation on all xy points, and `tri_df` which is `df_arcos_frame` with a new `'layer'` column attached
6. Output: you can take `tri_df['layer'].max()` for each t to get the "wave reach" at that t

### Questions / todos:
1. For most real CEs I am starting with the first t and defining that as my core cells, but ARCOS binarization is a little too strict and most times there are too many cells appearing in the first t. By eye, you can tell before ARCOS detects it that a few cells actually begin to binarize a little. 
    - Could be fixed by re-running ARCOS with a lower binarization threshold??
2. For very far-traversing waves (long linear sim) I am arbitrarily counting a huge number of layers (n_layers=40) but this means that dijkstra will be inefficiently counting basically the entire graph of the entire CE, even if the CE begins very small. This may waste time, for example if we have a huge wave that traverses literally the entire well, and all cells had participated in that CE at some point. 
    - Maybe could somehow guess the appropriate n_layers at the very beginning? 
        1. which t does the CE have the most points -> 
        2. graph the CE at its largest extent -> 
        3. run an unrestricted dijkstra search once just to estimate how far it goes -> 
        4. properly run dijkstra on all frames with an n_layers based on that estimate, maybe +3 or something just to make sure we are safe

![alt text](output-plots/dijkstra/flowchart-1.jpg)