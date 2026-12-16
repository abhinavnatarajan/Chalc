..  Chalc documentation master file, created by
    sphinx-quickstart on Thu Aug 24 18:00:30 2023.
    You can adapt this file completely to your liking, but it should at least
    contain the root `toctree` directive.
.. role:: underline
    :class: underline

Chalc Documentation
===================
Chalc is a Python package for analysing spatial relationships between point clouds using techniques from topological data analysis.
Given a labelled point cloud---in other words, a collection of point clouds---in Euclidean space, Chalc can compute:

#. 1-parameter chromatic Delaunay filtrations arising from the data.
   These are combinatorial-geometric structures that capture the spatial arrangement of points clouds and their relationships.
#. 6-packs of persistent homology modules that arise from these filtrations.
   These are algebraic structures that capture the births of deaths of topological features in the point clouds, as well as births and deaths of topological relationships between the point clouds.
#. Representative cycles (visualizations) for each topological feature or relationship from the 6-packs.
#. A sheaf of persistence modules, indexed by the poset of all subsets of labels in the data.
   Each stalk of the sheaf over a set of labels is the persistent homology of the subset of data carrying those labels.
#. Multiparameter chromatic Delaunay filtrations, discretized to a grid of parameters.

Chalc is named for :underline:`ch`\ romatic :underline:`al`\ pha :underline:`c`\ omplexes, which were defined in :ref:`[1] <1>`, but the package can also compute chromatic Delaunay--Čech and chromatic Delaunay--Rips filtrations, which are based on the ideas in :ref:`[2] <2>`.
Chalc is written in C++ and relies on the `Computational Geometry Algorithms Library (CGAL) <https://www.cgal.org>`_ for geometric computations, `Phimaker <https://github.com/tomchaplin/phimaker>`_ for persistent homology calculations, and `Intel OneAPI Threading Building Blocks (TBB) <https://www.threadingbuildingblocks.org>`_ for parallelism.

Here are some key features of Chalc:

#. Internal computations use multiple precision exact arithmetic for degenerate or near-degenerate point configurations, or when numerical instability is detected.
#. Clearing optimisation from :ref:`[4] <4>` for persistence module computations.
#. Lock-free computation of persistence modules using the algorithm of :ref:`[3] <3>` when representative cycles are not needed.
#. Parallelism is used wherever possible to speed up geometric computations (unless explicitly disabled).
#. Dedicated optimizations used internally for low-dimensional point clouds.

There are no constraints on the dimensionality of the point clouds that Chalc can handle, and up to 16 colours are supported.
However, the package is primarily intended for 2D and 3D point clouds with two or three colours and a few thousand points.
You may run into significant memory bottlenecks in higher dimensions or with more colours unless you have very few points.

    Note that the speedup from parallelism is not linear and depends on the system memory bandwidth, since the computations are memory bound.
    In practice, the higher the data transfer rate of the system RAM, the better the scaling.
    On a laptop, even 2 threads might be sufficient to saturate the memory bus.

Contributing
------------
Writing a mathematical library that is performant, bug-free, composable, and well-documented is a considerable task, and we welcome contributions from users of this package.
If you find a bug, or an error in the documentation, or have a feature request, or would like to contribute, please open an `issue on the GitHub repository <https://github.com/abhinavnatarajan/Chalc/issues>`_.
If you have a question about how to use the package, please open a `discussion on the GitHub repository <https://github.com/abhinavnatarajan/Chalc/discussions>`_.

Documentation index
-------------------
.. toctree::
    :name: toc
    :maxdepth: 2

    installation
    example
    thread_safety
    API
    license

.. sidebar-links::
    :github:
    :pypi: chalc

Citing this Software
--------------------
If you find Chalc useful, please consider citing it as below:

.. _Morse Theory for Chromatic Delaunay Triangulations:
.. tab-set::

    .. tab-item:: Text
        :sync: text

        Abhinav Natarajan, Thomas Chaplin, Adam Brown, and Maria-Jose Jimenez. "Morse Theory for Chromatic Delaunay Triangulations". May 30, 2024. arXiv: `2405.19303 <https://arxiv.org/abs/2405.19303>`_.

    .. tab-item:: BibTex
        :sync: bibtex

        .. code-block:: bibtex

            @misc{natarajan2024morse,
            title={Morse Theory for Chromatic Delaunay Triangulations},
            author={Abhinav Natarajan and Thomas Chaplin and Adam Brown and Maria-Jose Jimenez},
            year={2024},
            eprint={2405.19303},
            archivePrefix={arXiv},
            primaryClass={math.AT}
            }

See Also
--------
The Python package `chromatic-tda <https://pypi.org/project/chromatic-tda/>`_ is written and maintained by the authors of :ref:`[1] <1>`, the original creators of chromatic alpha filtrations, and we are indebted to them for their work.
Chromatic-tda can compute chromatic alpha filtrations, the associated six-packs of persistence modules, and cycle representatives.

Chalc can compute chromatic Delaunay--Čech and chromatic Delaunay--Rips filtrations, as well multiparameter filtrations, which chromatic-tda does not currently support.
Chalc is generally faster than `chromatic-tda` since many of the heavy computations in Chalc are written in C++.

References
----------
#. .. _1:

   Sebastiano Cultrera di Montesano, Ondřej Draganov, Herbert Edelsbrunner, and Morteza Saghafian. "Chromatic Alpha Complexes". Feb. 7, 2024. arXiv: `2212.03128 <https://arxiv.org/abs/2212.03128>`_.

#. .. _2:

   Abhinav Natarajan, Thomas Chaplin, Adam Brown, and Maria-Jose Jimenez. "Morse Theory for Chromatic Delaunay Triangulations". May 30, 2024. arXiv: `2405.19303 <https://arxiv.org/abs/2405.19303>`_.

#. .. _3:

   Dmitriy Morozov and Arnur Nigmetov. 2020. Towards Lockfree Persistent Homology. In Proceedings of the 32nd ACM Symposium on Parallelism in Algorithms and Architectures (SPAA '20). Association for Computing Machinery, New York, NY, USA, 555–557. `<https://doi.org/10.1145/3350755.3400244>`_.

#. .. _4:

   Bauer, U., Kerber, M., Reininghaus, J. (2014). Clear and Compress: Computing Persistent Homology in Chunks. In: Bremer, PT., Hotz, I., Pascucci, V., Peikert, R. (eds) Topological Methods in Data Analysis and Visualization III. Mathematics and Visualization. Springer, Cham. `<https://doi.org/10.1007/978-3-319-04099-8_7>`_.
