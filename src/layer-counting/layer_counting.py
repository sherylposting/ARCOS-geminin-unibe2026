import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import Delaunay
from matplotlib.collections import LineCollection

def plot_tri(points, tri, tri_layers_df, image=None, show_mesh=True, labels="track_id", xlim=None, ylim=None, figsize=(8, 8), ax=None, legend=True, vmin=None, vmax=None, cmap=None, size=30, legend_max=4):
    """
    Takes input from Scipy triangulation. Draws the triangulation mesh of all cells in grey. 
    
    Optionally, if you provide a tri_layers_df which also includes a "layer" column provided by Scipy dijkstra, it colors the selected cells by neighbor count / layer.

    points: (n, 2) array of x, y coordinates; row i is vertex i
    tri: the Delaunay object built from exactly these points
    tri_layers_df: table of the selected cells with "vertex_id" column. can also include "track_id", "cl_id", and "layer"

    labels: name of a tri_layers_df column to print next to each selected cell ("track_id", "vertex_id"), or None for no text.
    ax: draw into this existing axes (used for montages); if None a new figure is made
    legend: show the layer colour legend
    cmap: a list of hex codes to color according to neighbor count
    size: the size of the points to plot
    legend_max: how many colors to go up to on the plotted legend
    """

    # figure: new one, or the axes we were given
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    # plot background image, triangulation mesh, and every cell as a light grey dot
    if image is not None:
        ax.imshow(image, cmap="Greys", interpolation="none",
                  vmin=image.min() if vmin is None else vmin,
                  vmax=image.max() if vmax is None else vmax)
    if show_mesh:
        ax.triplot(points[:, 0], points[:, 1], tri.simplices, alpha=0.3, linewidth=0.5, color="yellow")
    ax.plot(points[:, 0], points[:, 1], 'o', markersize=size**0.5/2, color="lightgrey", zorder=2)

    # legend, zoom, title
    if cmap is None:
        raise ValueError("cmap must be provided as a list of hex codes")

    palette = lambda l: cmap[l % len(cmap)]
    handles = [Line2D([], [], marker="o", ls="", color=palette(l),
                      label="core cells" if l == 0 else f"layer {l}") for l in range(legend_max+1)]
    # plot legend
    if legend: ax.legend(handles=handles, loc="upper right")
    if xlim: ax.set_xlim(xlim)
    if ylim: ax.set_ylim(ylim)

    # break, only plot mesh if tri_layers_df is empty
    if tri_layers_df is None:
        print('layers sim_df is empty')
        return fig, ax

    # check inputs
    assert len(points) == tri.npoints, f"{len(points)} points but triangulation has {tri.npoints}"
    selected = tri_layers_df.drop_duplicates("vertex_id")

    # build vertex index: layer and cl_id
    # check whether layer and cluster id were provided
    layer_of = selected.set_index("vertex_id")["layer"] if "layer" in selected.columns else pd.Series(dtype="int64") # make it an empty pd series if no input layer is detected, rather than None, so that later len() checks don't break
    # cnr.bin NaN flag is important for marking core cells with a ring, if they happen to be off
    bin_of = selected.set_index("vertex_id")["cnr.bin"] if "cnr.bin" in selected.columns else pd.Series(dtype="int64")
    n_layers = int(layer_of.max()) if len(layer_of) else 0

    # plot the selected cells, drawn layer by layer in that layer's colour
    # zorder makes inner layers sit on top of outer ones

    for l in range(n_layers + 1):
        ids = layer_of.index[layer_of == l].to_numpy()      # vertex ids in this layer
        if len(ids) == 0:
            continue

        # only layer 0 can be a ring: core cells that aren't binarized at this frame
        ring = np.zeros(len(ids), dtype=bool)
        if l == 0:
            ring = (bin_of.reindex(ids) != 1).to_numpy(dtype=bool)

        z = 3 + (n_layers - l)
        ax.scatter(points[ids[ring], 0], points[ids[ring], 1], s=size,
                   facecolors='none', edgecolors=cmap[0], linewidths=1.5, zorder=z)
        ax.scatter(points[ids[~ring], 0], points[ids[~ring], 1], s=size,
                   color=palette(l), zorder=z)

    # text next to each selected cell: the chosen column's value, placed at that cell's coordinates
    if labels is not None:
        for v, text in zip(selected["vertex_id"], selected[labels]):
            ax.annotate(str(text), points[v], fontsize=7, xytext=(3, 3), textcoords="offset points", zorder=10, color="lightgrey")

    return fig, ax

def dijkstra_per_frame(df_arcos_data, picked_t, picked_track, picked_cl_id=None, tri_objs=None, n_layers=4, max_dist=150, ce_only=False, discard_nonbin=True, verbose=True, return_core=False):
    """
    Takes the arcos dataframe, some user-defined track ids and cluster ids, and uses Scipy dijkstra to count the neighbors / layers of propagation. Returns an arcos dataframe with a new "layer" column. Works only on one frame at a time (picked_t). 

    df_arcos_data: the arcos dataframe with columns 'x', 'y', 't', and 'track_id', optionally 'cl_id'
    picked_t: the time point for which to run the dijkstra analysis
    picked_track: a list of user-defined track_ids to designate as the core cells / starting nodes for dijkstra
    picked_cl_id: optional only if ce_only=True, an int for the designated cluster event to restrict dijkstra search to.

    tri_objs: tuple of (tri, indptr, indices) for large-scale reuse of expensive triangulation objects,if you have already calculated all of these for all the relevant frames
    n_layers: maximum search distance to restrict dijkstra to, all nodes beyond this distance will be inf
    max_dist: maximum pixel distance to restrict dijkstra to, mostly to eliminate horrible long triangulation edges that tend to occur at the edges of the image
    ce_only: if False, dijkstra will only count points within the designated picked_cl_id, otherwise it will freely include all cells from the triangulation regardless of if they ever participated in the event
    discard_nonbin: the actual dijkstra search will occur over all cells regardless of if they are binarized or not, when True this will discard cells which aren't binarized, at the end
    return_core: if True, the picked_track cells will always be returned as NaN so you can choose to plot a ring over them, even while off. when False, all NaNs will be dropped and you cannot always plot the core cells if they disappear
    verbose: will just print a message about the picked track ids and their vertex ids, probably dont need it
    """

    # focus on one frame
    arcos_frame = df_arcos_data[df_arcos_data['t'] == picked_t]

    # new col: build vertex_id in order of original index. is arbitrary and unrelated to track_id, will be rebuilt every frame. but needed to align tri and dijkstra back to the arcos df
    arcos_frame = arcos_frame.reset_index(drop=True)
    arcos_frame['vertex_id'] = arcos_frame.index

    # convert picked track ids to vertex ids
    picked_v = arcos_frame.loc[arcos_frame['track_id'].isin(picked_track), 'vertex_id'].to_numpy()

    # point out the picked_track points which arent present in this frame
    missing = sorted(set(picked_track) - set(arcos_frame['track_id']))

    pts = arcos_frame[['x', 'y']].to_numpy()

    # make new tri objects unless we're doing high-throughput pre-calculated tri objects
    if tri_objs is None:
        tri = Delaunay(pts)
        indptr, indices = tri.vertex_neighbor_vertices
    else:
        tri, indptr, indices = tri_objs

    # adj: make tri into csr object to pass to dijkstra
    adj = csr_matrix((np.ones(len(indices)), indices, indptr), shape=(len(pts),) * 2).tocoo() # .tocoo to calculate length easily

    # keep: omit edges from dijkstra that are giga long
    length = np.hypot(*(pts[adj.row] - pts[adj.col]).T)
    keep = length <= max_dist

    if ce_only == True:
        # directly from df_arcos_data input: pick all track ids that ever participated, grab those at that t regardless of if they're binarized at the time or not, give graph to dijkstra
        cluster_frame = df_arcos_data[(df_arcos_data['cl_id'] == picked_cl_id)]
        cl_tracks = cluster_frame['track_id'].unique().tolist()
        in_cl = (arcos_frame['track_id'].isin(cl_tracks)).fillna(False).to_numpy(dtype=bool)
        keep &= in_cl[adj.row] & in_cl[adj.col]

    # apply keep as mask to adj
    adj = csr_matrix((np.ones(keep.sum()), (adj.row[keep], adj.col[keep])), shape=adj.shape)

    # run dijkstra
    hops = dijkstra(adj, unweighted=True, indices=picked_v, min_only=True, limit=n_layers)

    # clean df for output
    # remove inf vertices (too far to reach)
    tri_df = arcos_frame.loc[np.isfinite(hops),:].copy()
    tri_df['layer'] = hops[np.isfinite(hops)].astype(int) # convert layers to int assuming we keep unweighted dijkstra

    # drop non binarized cells
    if discard_nonbin == True:
        tri_df = tri_df[tri_df['cnr.bin'] == 1]

    if return_core == True:
        core = arcos_frame.loc[arcos_frame['track_id'].isin(picked_track)].copy()
        core['cnr.bin'] = np.nan
        core['layer'] = 0
        tri_df = pd.concat([tri_df, core], ignore_index=True)

    if len(tri_df) == 0:        # track missing
        return None, tri, adj

    if verbose == True:
        print(f"picked track IDs: {picked_track}")
        print(f"these correspond to vertex IDs: {picked_v}")
        if missing:
            print(f"not present in this frame: {missing}")
    
    return tri_df, tri, adj

def plot_adj(adj, points, ax=None, tri=None, image=None, figsize=(8, 8),
             edge_color="yellow", edge_width=1, mesh_color="cyan",
             mesh_alpha=0.6, mesh_width=0.4, title=None):
    """
    Draw the edges of a sparse adjacency matrix (e.g. the `adj` returned by
    dijkstra_per_frame) as line segments, i.e. the graph dijkstra actually searched.

    adj:    scipy sparse matrix (n, n); edge i-j is drawn once even if stored both ways
    points: (n, 2) array of x, y coordinates, row i = vertex i (e.g. tri.points)
    ax:     existing axes to draw into; if None a new figure is made
    tri:    optional Delaunay object; if given, the full triangulation is drawn under
            the edges (so removed edges, e.g. > max_dist or outside the cluster, show up)
    image:  optional background image
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    if image is not None:
        ax.imshow(image, cmap="Greys", interpolation="none")

    if tri is not None:
        ax.triplot(points[:, 0], points[:, 1], tri.simplices,
                   color=mesh_color, alpha=mesh_alpha, linewidth=mesh_width)

    coo = adj.tocoo()
    keep = coo.row < coo.col  # each undirected edge once
    segments = np.stack([points[coo.row[keep]], points[coo.col[keep]]], axis=1)
    ax.add_collection(LineCollection(segments, colors=edge_color,
                                     linewidths=edge_width, zorder=3))

    ax.autoscale_view()
    ax.set_aspect("equal")
    if title:
        ax.set_title(title)
    return fig, ax