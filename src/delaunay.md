0. At the beginning:
    - Join the `'cl_id'` column from `df_ce_filt` to the full raw arcos dataframe (`df_arcos_data`) so that we can work with one all-purpose object for the whole analysis. This provides `cl_id` only for points which passed the eps, min neighbors, duration thresholds from the earlier ARCOS run.
    - Run the triangulation for just one frame
    - Run `plot_tri` just to see the track ids on that frame, so you can choose which track ids to plot later

1. Feed it the full raw arcos dataframe (`df_arcos_data`). The relevant columns are: t, xy coordinates, track_id,
2. For loop - subset one t, only one frame at a time: `df_arcos_frame`
3. Preprocesing in `dijkstra_per_frame()`:
    - Runs Scipy `Delaunay()` on ALL xy arcos coordinates in the image to create a triangulation mesh. This is the input graph needed to run Dijkstra. This also produces a new `vertex_id` column which is arbitrarily assigned with each triangulation for every frame.
    - We also get `tri.vertex_neighbor_vertices` which provides the graph in a compressed format, `indptr` marks where each vertexes neighbors begin and end, `indices` stores the neighboring vertex numbers. Ex. the neighbors of vertex 'i' are `indices[indptr[i]:indptr[i+1]]`. So it's a neighbors matrix for each point, aka the adjacency matrix
    - Convert that into our adjacency matrix `adj`, which is some `csr_matrix` object which Scipy dijkstra accepts.
    - Omit giga-long edges like at the borders of the image (>`max_dist`)
    - If `ce_only=True`, omit from the matrix any points which do not have `cl_id` belonging to the user-defined `picked_cl_id`. So Dijkstra will not see those in the graph at all, only cells which had participated in the `cl_id` at some point. But basically it sees the whole graph of any point who participated in the `cl_id`, and gets their coordinates at that `t`. This also naturally restricts it to binarized cells only.
    - EDGE CASE: Furthermore, if a point was somehow marked to belong to that `cl_id` but is no longer reachable by an edge (like one cell turned off in-between / the signal travels too far), dijkstra will no longer see it in its graph. So this needs to be fixed eventually, if we assume we will track very far-travelling clusters. (TODO: check cl_id first, pass to the function just all points across all times who belonged to the cl_id, pick the track_ids, pick the track_id's xy coordinates at that t, make that the graph for dijkstra, later on we just plot based on binarization?)
4. Actually running Scipy `dijkstra()` in `dijkstra_per_frame()`:
    - Pass in the triangulation mesh and point cloud as our graph. Create a set of all "unvisited" nodes
    - Each edge in the triangulation will be assigned a distance / weight = 1, so this purely counts number of edges traversed, not real distance.
    - Our "start" nodes will be the core cells / first cells of the cluster
    - Assign each node a distance from one of the "start" nodes. Start nodes = 0, all other nodes = inf (unreachable)
    - Pick a "current" node: the one with the smallest finite distance, ex. one of our starting nodes. Consider each of its unvisited neighbors. Add the total distance +1 per edge away that it is
    - Conclude that a node is finished and can be omitted from our search, if we have exhausted all of the edges between it to its neighbors
    - Repeat for all the other unvisited nodes. We will naturally re-calculate distances multiple times to nodes that have multiple neighbors, but we just keep the cumulative distance that is the shortest.
    - We can also decide `n_layers` to omit further searching beyond nodes which have already hit a maximum n distance, which saves time
    - Uses "priority queue"
    - https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.csgraph.dijkstra.html
5. Anyway the gist is that each arcos point will be assigned a "layer" count, indicating its distance in n-neighbors traversed. This gets neatly joined into the original `df_arcos_frame` along the `vertex_id`. So the final output object is `tri` which is the full triangulation on all xy points, and `tri_df` which is `df_arcos_frame` with the "layer" column attached