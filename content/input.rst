Input files
===========


inpsd.dat
---------

A file with the hardcoded name ``inpsd.dat`` is the main input file necessary to run UppASD. Contained in this file are also the names of the files containing the exchange interactions, the atomic positions, and the atomic moments. Although the names of these files are arbitrary, in this manual they are referred to as the ``jfile``, ``posfile`` and ``momfile``, respectively. Other optional files containing information such as the uniaxial anisotropy and the Dzyaloshinskii-Moriya vectors may also be included, as described below.

The input format is keyword based. The code is programmed to search for given keywords, and then read in the values that follow. If no keyword is given, a default value is set. As an example of a standard ``inpsd.dat`` file layout, input for Fe in body centered cube (bcc) structure is shown below (as found in the examples directory). More advanced examples like supercells and random alloys follows later, but let's keep things simple for now::

  simid bccFe100                                    
  ncell  12              12              12  System size            
  BC     P               P               P   Boundary conditions (0=vacuum, P=periodic)
  cell  -0.5000000000    0.5000000000    0.5000000000
         0.5000000000   -0.5000000000    0.5000000000
         0.5000000000    0.5000000000   -0.5000000000
  Sym    0  Symmetry of exchange bonding vectors (0 for no, 1 for cubic, 2 for 2d cubic, 3 for hexagonal)
  
  posfile    ./posfile
  momfile    ./momfile
  exchange   ./jASD1
  anisotropy ./kfile
  
  do_ralloy  0
  Mensemble  1
  tseed      4499
  maptype    1
  
  SDEalgh    1                         SDE solver: 1=midpoint, 2=heun, 3=heun3, 4=Heun_proper, 5=Depondt
  Initmag    3                         Initial config of moments (1=random, 2=cone, 3=spec., 4=file)
  #restartfile ./restart.bccFe100.out
  
  ip_mode     M                        Initial phase parameters
  ip_mcanneal 1                        --
  10000 300 1.00e-16 0.3               --
  
  mode     M                           S=SD, M=MC
  temp     300                         Measurement phase parameters
  mcNstep  50000
  Nstep    50000
  damping  0.1
  timestep 1.0e-16
  
  do_avrg        Y                     Measure averages
  
  do_cumu        Y
  cumu_step      50
  cumu_buff      10
  
  do_tottraj     N                     Measure moments
  tottraj_step   1000
  
  plotenergy     1
  
  do_sc          C
  do_ams         Y
  do_magdos      Y
  magdos_freq    200
  magdos_sigma   30
  qpoints        C
  
  do_stiffness   Y
  eta_max        12
  eta_min        6
  alat           2.83e-10
  
  
While the meaning of most of the entries in this particular example may be obvious, each input field will be described later in this manual. In short, the input will perform a Monte Carlo simulation at T=300 K allowing 10 000 steps to reach equilbrium and then 50 000 steps to measure observables. However, it is also clear that more information than in ``inpsd.dat`` are required and must be read in from external files in order for the system to be fully defined. These are:
  

posfile
-------

The positions of the atoms in the unit cell are given in basis vector coordinates.

.. or in Cartesian coordinates.

While these can be listed directly in the ``inpsd.dat`` file, it is typically more convenient to give them in an external file, ``posfile``. For the example above the positions are given as::

  1 1   0.000000  0.000000  0.000000

The first entry indicates the *site number*, whereas the second one indicates the *atom type*. The concept of atom type is central when setting up UppASD simulations because every ``type`` is associated with a particular set of exchange couplings. In this specific case there is only one atom type (and one site), namely Fe with atomic position at the origin.

.. %In the case of random alloy, two extra columns are required for atom component (third column) and its concentration (fourth %column). In the case of a binary 30-70 AB alloy in the B2 structure, the corresponding \rfilename{posfile} looks like:

.. %\begin{fBox} \index{Random alloy}
.. %\begin{Verbatim} 
.. %1 1 1  0.30     0.000000  0.000000  0.000000
.. %1 1 2  0.70     0.000000  0.000000  0.000000
.. %2 1 1  0.30     0.500000  0.500000  0.500000
.. %2 1 2  0.70     0.500000  0.500000  0.500000
.. %\end{Verbatim} 
.. %\end{fBox}


momfile
-------

This file lists the magnetic moments of the atoms in the unit cell. Also, if the ``initmag`` entry is set to 3, the initial direction of the moments is read from this file. For bcc Fe::

  1 1 2.2459 0.0 0.0 1.0 

The first entry indicates the site number (same as first column in posfile), the second entry the chemical type (always 1 for non-random systems), and the third entry indicates the magnitude of the magnetic moment in :math:`\mu_{\mathrm{B}}`, as calculated or estimated from an electronic structure calculation or similar. The last three entries indicate the initial :math:`x`, :math:`y`, and :math:`z` components of the moment (assuming ``initmag`` is set to 3).

.. %For random alloy, magnetic moment of each type is needed. For binary a AB alloy (like Fe-Ni) in the B2 structure, the corresponding %\rfilename{momfile} :
..
.. %\begin{fBox} \index{Random alloy}
.. %\begin{Verbatim}
.. %1 1 2.23 1.0 0.0 0.0
.. %1 2 0.60 1.0 0.0 0.0 
.. %2 1 2.23 1.0 0.0 0.0
.. %2 2 0.60 1.0 0.0 0.0 
.. %\end{Verbatim}  
.. %\end{fBox}


.. _exchange:

exchange
--------

This file lists the exchange couplings within the system. The content and length of this file depends on the symmetry of the system, and the number of atom types present. If no symmetry is used, *i.e.* ``sym 0`` (as in example), all exchange interactions within each interaction shell must be specified. The first shell of the bcc lattice contains 8 interactions, so for ``sym 0`` 8 eight couplings need to be specified in the exchange file. If symmetry is used, then only one interaction in each shell is specified and the program will automatically find the other couplings within the shell depending on the crystal symmetry. For the present Fe example using maptype 1, the first line reads::

  1 1 -0.500 -0.500 -0.500 1.359407144 0.866

The first two entries indicate the sites, which corresponds to the types that one whishes to map, :math:`i` and :math:`j`. In this case as both atoms have the same type, one can indicate the interactions between atoms in site 1 and 2, as 1-1. An example on how to deal with more atom types in the unit cell will be presented later in the manual.

The third, fourth and fifth entries specify the interaction vector between the atoms and depending on choice of the maptype, it has different meaning. Using maptype 1, the vector is specified in Cartesian coordinates. If the SPR-KKR software is used, this corresponds to columns eight, nine and ten in the exchange parameter outfile.
If instead maptype 2 is used, the coordination vector is specified in lattice coordinates and the first line in jfile modifies to::

  1 1 -1 -1 -1 1.359407144 0.866

Once again taking SPR-KKR as an example, that corresponds to columns five, six and seven in the exchange parameters outfile.
The sixth entry in jfile is the exchange energy in mRy and the last entry (not read and optional) is the distance between atoms.

These files together with the inpsd.dat forms the minimal set that is required to run a full ASD or MC simulation. Optionally, there are plenty other external files that may be used for more specific applications and features.  

.. %In systems with more than one atom type, the exchange parameters need to be defined between all atoms (\textit{i.e.} for 2 atoms %the interactions are between the 1-1, 1-2, 2-1 and 2-2 atoms). Note also that if no symmetry is assumed  (\rkeyword{sym} is set to 0), %then the $J_{ij}$  parameters  need to be specified for all neighbours, even those belonging to the same coordination shell.
.. 
.. %In case of random alloy, the \rfilename{jfile} has two additional columns specifying interactions between atom types, like A-A, A-B, B-%A and B-B interactions for a binary alloy. For a B2 binary alloy (model system with only NN interactions), the corresponding %\rfilename{jfile} looks like:
.. 
.. %\begin{fBox} \index{Random alloy}
.. %\begin{Verbatim}
.. %1 1 1 1   0.5 0.5 0.5   1.00000
.. %1 1 1 2   0.5 0.5 0.5   0.50000
.. %1 1 2 1   0.5 0.5 0.5   0.50000
.. %1 1 2 2   0.5 0.5 0.5   0.20000
.. %\end{Verbatim} 
.. %\end{fBox}
.. 

Random alloys and more than one atom in the cell
------------------------------------------------

When the system of interest contains more than one atom in the cell and/or have some chemical disorder, then the setup naturally becomes slightly more complicated. The necessary modifications in the input files are here demonstrated using the system FeCo (found in the examples directory) with the composition 50-50 an example. We are using two different setups for the system, either using an ordered "supercell" or as a random binary alloy. 
 
**FeCo supercell (B2)**
An ordered structure of FeCo with 50-50 composition can be represented in the B2 (CsCl) crystal structure which is a simple cubic lattice with two basis atoms. The Fe atoms occupy the corners and Co atoms the center. In the inpsd.dat input file, the Bravais lattice vectors needs to be specified for the simple cubic lattice::

  cell   1.00000   0.00000   0.00000         
         0.00000   1.00000   0.00000
         0.00000   0.00000   1.00000

The next step is to specify the basis, i.e. the positions of the Fe and Co atoms. We recommend as in the previous example of Fe, always use a separate file (posfile). Fe and Co occupy two different sites in the cell and are of different atom types, the posfile then takes the form::
 
  1 1   0.000000  0.000000  0.000000
  2 2   0.500000  0.500000  0.500000

First line, denotes the Fe atom that is site number 1 and atom type 1 (first and second column) with position 0 0 0 (corner). Second line is the corresponding information for the Co atom that has position 0.5 0.5 0.5 (center in cell). Once the atom type numbers are set in this file, it will carry over the information in the other files which then needs to be consistent. Now when the simulation cell is set up, we need to specify the magnetic moments and then the (exchange) interactions between them. Starting with magnetic moments, the corresponding momfile::

  1 1 2.7207 0.0 0.0 1.0 
  2 1 1.7202 0.0 0.0 1.0

Once again, the first line specifies the Fe (with site number 1 and chemical type 1) with moment 2.7207 :math:`\mu_{\mathrm{B}}` (from a DFT calculation) and initial moment direction along the z-direction (``initmag`` 3). The second line specifies the same information but for site number 2, i.e. Co that has moment 1.7202 :math:`\mu_{\mathrm{B}}` from calculation.

Now that both the cell and magnetic moments on each site are specified, what is left to do is the specification of exchange interactions between the moments. From experience, this is the most crucial part in the setup, and most easily to get it wrong. The full jfile in the example is longer than specified here (due to the lack of symmetry), here we only show one of the nearest neighbour interactions. We have Fe and Co moments in the cell, a Fe moment could interact with other Fe (Fe-Fe) or with Co (Fe-Co). Vice versa, a Co moment could interact with Fe (Co-Fe) or with other Co (Co-Co). To be complete, we need to specify all the interactions, i.e. Fe-Fe, Fe-Co, Co-Fe and Co-Co interactions. The jfile (using ``maptype`` 2) then contains the following blocks::

  1 1  0  0 -1   0.031818272 1.000
  1 2  0  0  0   1.839624404 0.866
  2 1  0  0  0   1.839624404 0.866
  2 2  0  0 -1   0.059966387 1.000

Remember that the ``types`` of atoms that the exchange interactions is valid for, are given in the first two columns of the jfile which specify the ``sites`` :math:`i` and :math:`j`.  The sites correspond to the information given in the posfile. First line then specifies a Fe-Fe interaction, second line Fe-Co, third line Co-Fe and fourth line Co-Co. 

**FeCo random alloy**
UppASD has the capability to deal with chemical disorder in one or several sublattices of a system. Taking Fe-Co as example, it is natually occuring in the bcc lattice (for Co concentrations less  than :math:`\approx 70\%` with random arrangement of the Fe and Co atoms. Internally within the program, a supercell is created with the target composition set by the user. The required input files needs some modifications that are discussed here. First of all, the flag do_ralloy in the inpsd.dat file needs to be set to 1. Then, as ususal, the Bravais lattice needs to be specified and in this case we are using the primitive bcc lattice with its lattice vectors::

  cell         -0.5000000    0.5000000    0.5000000
                0.5000000   -0.5000000    0.5000000
                0.5000000    0.5000000   -0.5000000

So far, the setup is not any different from a non-random system. However, the position file looks a bit different. Now we have two chemical types (Fe and Co), each with a certain concentration, that are both situated on the same sublattice::

  1 1 1  0.500   0.000000  0.000000  0.000000
  1 1 2  0.500   0.000000  0.000000  0.000000

Compare to non-random systems, the posfile now has two additional columns. The third column specify the chemical type (Fe or Co), each with its concentration (fourth column). The concentrations do not need to add up to 100%, if smaller then the system becomes diluted with random voids (vacancies) in it. In the present example, Fe (chemical type 1) and Co (chemical type 2) both have 50\% concentration. Next, we need to specify the magnetic moments on each sublattice and for each chemical type. The corresponding momfile::

  1 1 2.4850 0.0 0.0 1.0
  1 2 1.7041 0.0 0.0 1.0

The first column always specifies the site number (same as column 1 in the posfile) and column 2 specifies the chemical type (same as column 3 in the posfile). In the example, the first line corresponds to Fe moment and second line the Co moment. The only remaining part is the specification of exchange interactions. Somewhat similar to the FeCo B2 example, we have four distinct set of exchange interactions (Fe-Fe,Fe-Co,Co-Fe and Co-Co), however in this case all interactions are taking place within the same sublattice. A subset of the jfile (first shell) has the following shape (``maptype`` 2)::

  1 1 1 1 -1 -1 -1 1.970049732 0.866
  1 1 1 2 -1 -1 -1 1.947329604 0.866
  1 1 2 1 -1 -1 -1 1.947329604 0.866
  1 1 2 2 -1 -1 -1 1.238957583 0.866

The first and second columns are the same as the jfile for non random systems and specifies the *sites* :math:`i` and :math:`j` and thus their corresponding atomic (sublattice) *types*. In this case, we only have one sublattice so it is 1 for all interactions. The third and fourth columns specifies the chemical types of the atoms on that particular sublattice and from top to bottom in this example that means Fe-Fe, Fe-Co,Co-Fe and Co-Co interactions.


inpsd.dat keywords
------------------

UppASD features more than 600 keywords for the ``inpsd.dat`` file. They are described in the following, grouped according to their usage. Where applicable, the default value for the keyword is given in italics or stated explicitly as *Default*. Keywords are case insensitive, and lines starting with ``#``, ``%``, ``*``, ``=`` or ``!`` are treated as comments.

.. this is subset of the more relevant flags available for inpsd.dat


System parameters
^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  simid        |    The 8 character long simulation id. All output files will include the ``simid`` as a label.         |
+---------------+--------------------------------------------------------------------------------------------------------+
|  cell         |    The three lattice vectors describing the cell.                                                      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  ncell        |    Number of repetitions of the cell in each of the lattice vector directions.                         |
+---------------+--------------------------------------------------------------------------------------------------------+
|  bc           |    Boundary conditions (P=periodic, 0=free).                                                           |
+---------------+--------------------------------------------------------------------------------------------------------+
|  natoms       |    Number of atoms in one cell. (Not needed if a ``posfile`` is provided)                              |
+---------------+--------------------------------------------------------------------------------------------------------+
|  ntypes       |    Number of types atoms in one cell. (Not needed if a ``posfile`` is provided)                        |
+---------------+--------------------------------------------------------------------------------------------------------+
|  posfile      |    External file for the positions of the atoms in one cell, with the site number and type of the      |
|               |    atom.                                                                                               |
+---------------+--------------------------------------------------------------------------------------------------------+
|  momfile      |    External file describing the magnitudes and directions of magnetic moments.                         |
+---------------+--------------------------------------------------------------------------------------------------------+
|  posfiletype  |    Flag to change between *C=Cartesian* or *D=direct* coordinates in posfile.                          |
+---------------+--------------------------------------------------------------------------------------------------------+
|  set_landeg   |    Flag for assigning different values of the gyromagnetic factor for the moments. Set to 0 by         |
|               |    default.                                                                                            |
+---------------+--------------------------------------------------------------------------------------------------------+



**Further keywords**

.. tabularcolumns:: |l|l|

+-----------------+--------------------------------------------------------------------------------------------------------+
|  scalefac       |    Value: real. Scaling factor applied to the lattice vectors given by ``cell`` before the geometry is |
|                 |    set up. Intended mainly for testing/debugging. Default: ``1.0``.                                    |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  positions      |    Value: integer N followed by N lines. Gives the atomic positions inline in ``inpsd.dat`` instead of |
|                 |    in a ``posfile``. The keyword is followed by the number of atoms :math:`N` and then :math:`N` lines |
|                 |    ``site type x y z``.                                                                                |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_prn_poscar  |    Value: 0/1. Write the full simulation cell (supercell vectors and all atom positions) to a          |
|                 |    VASP-style ``POSCAR`` file (0=off, 1=on). Default: ``0``.                                           |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_prn_elk     |    Value: 0/1. At the end of the simulation, write the geometry and final spin configuration in the    |
|                 |    ELK ``GEOMETRY.OUT`` format to the file ``GEOMETRY.OUT.uppasd`` (0=off, 1=on). Also writes          |
|                 |    ``posfile_cart``, ``momfile_cart`` and converts an exchange file ``JFILE`` to ``jfile_cart``.       |
|                 |    Default: ``0``.                                                                                     |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_read_elk    |    Value: 0/1. Read the atomic positions and the initial magnetic moments from an ELK ``GEOMETRY.OUT`` |
|                 |    file instead of from ``posfile``/``momfile`` (0=off, 1=on). The ``posfile`` is still read to assign |
|                 |    the atom types. Default: ``0``.                                                                     |
+-----------------+--------------------------------------------------------------------------------------------------------+


Hamiltonian parameters
^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  exchange     |    External file for Heisenberg exchange couplings on the form                                         |
+---------------+--------------------------------------------------------------------------------------------------------+

.. math::

   \mathcal{H}_{\mathrm{XC}} = - \sum_{i\neq j}J_{ij}  \mathbf{e}_i \cdot \mathbf{e}_j ,\label{XC_ham}

where :math:`J_{ij}` is the Heisenberg exchange interaction between atoms :math:`i` and :math:`j`. For an example of the file, see :ref:`exchange`.

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  dm           |    External file for Dzyaloshinskii-Moriya (DM) exchange couplings on the form                         |
+---------------+--------------------------------------------------------------------------------------------------------+

.. math::

  \mathcal{H}_{\mathrm{DM}} = - \sum_{i\neq j}\mathbf{D}_{ij} \cdot \left(\mathbf{e}_i \times \mathbf{e}_j\right),

where :math:`\mathbf{D}_{ij}` is the DM vector. The format is similar to that of the exchange file, *i.e.* in a 2d square lattice it may look something like::

  1 1  1.0000  0.0000 0.0000  0.30000  0.00000  0.00000
  1 1 -1.0000  0.0000 0.0000 -0.30000 -0.00000 -0.00000
  1 1  0.0000  1.0000 0.0000  0.00000  0.30000  0.00000
  1 1  0.0000 -1.0000 0.0000 -0.00000 -0.30000 -0.00000

The first two entries specify site numbers in the chemical unit cell. The third to fifth entries specify the vector :math:`\mathbf{r}_{ij}` in terms of the lattice vectors, and the final three entries specify the DM vector :math:`\mathbf{D}_{ij}`.

.. %Note that in this case the \rkeyword{maptype} flag has been set to 2 in the input file.

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  pd           |    External file for anisotropic symmetric exchange coupling on the form                               |
+---------------+--------------------------------------------------------------------------------------------------------+

.. math::

  \mathcal{H}_{\mathrm{ani}} = -\sum_{i\neq j} \sum_{\alpha,\beta}\mathbf{J}_{ij}^{\alpha \beta} \ m_i^{\alpha} m_j^{\beta},

where :math:`\mathbf{J}_{ij}^{\alpha \beta}` are the pd couplings and indices :math:`\alpha` and :math:`\beta` refer to the :math:`x`, :math:`y`, and :math:`z`-components of the spins. The format is similar to that of the exchange file. An example file for anisotropic symmetric exchange (here for ``maptype=1`` and ``posfiletype=D``) is::

  1  1   0.25  0.00 -0.25   0.00  0.00  0.00   0.00 -0.01  0.00   0.00  0.00  0.00

The first two entries indicate the site numbers :math:`i` and :math:`j`. The third, fourth and fifth entries specify the coupling vector, interpreted according to ``maptype`` as for the exchange file (here in direct coordinates). The sixth to fourteenth entries specify the full :math:`3\times 3` coupling tensor (in mRy) row by row, in the order :math:`J^{xx}`, :math:`J^{xy}`, :math:`J^{xz}`, :math:`J^{yx}`, :math:`J^{yy}`, :math:`J^{yz}`, :math:`J^{zx}`, :math:`J^{zy}`, :math:`J^{zz}`. For a symmetric coupling, :math:`J^{\alpha\beta}=J^{\beta\alpha}` must be given explicitly. For random alloys, the chemical types of :math:`i` and :math:`j` are given as two extra columns after the site numbers. The ``pd`` couplings are not symmetrized, so every coupling must be listed.

+---------------+--------------------------------------------------------------------------------------------------------+
|  bq           |    External file for biquadratic exchange coupling on the form                                         |
+---------------+--------------------------------------------------------------------------------------------------------+

.. math::

  \mathcal{H}_{\mathrm{bq}} = -\sum_{i\neq j}B_{ij} \left( \mathbf{e}_i\cdot\mathbf{e}_j \right)^2.

The format is identical to that of the ``exchange`` file discussed above, with the values for the exchange couplings :math:`J_{ij}` replaced by the biquadratic exchange couplings :math:`B_{ij}`.

+---------------+--------------------------------------------------------------------------------------------------------+
|  biqdm        |    External file for effective quadratic Dzyaloshinskii-Moriya coupling                                |
+---------------+--------------------------------------------------------------------------------------------------------+

.. \footnote{For a motivation of this coupling, see Giovannetti \textit{et al.}, Phys. Rev. Lett. \textbf{106}, 026401 (2011)}, which takes the form
   
.. math::

  \mathcal{H}_{\mathrm{biqdm}} = -\sum_{i\neq j}F_{ij} \left( \mathbf{e}_i\times\mathbf{e}_j \right)^2.

The format is identical to that of the ``exchange`` file discussed above, with the values for the exchange couplings :math:`J_{ij}` replaced by the quadratic effective Dzyaloshinskii-Morya exchange coupling :math:`F_{ij}`.

+---------------+--------------------------------------------------------------------------------------------------------+
|  do_jtensor   |    Value: 0/1. Use the tensorial (SKKR-style) form of the exchange,                                    |
|               |    :math:`\mathcal{H}=\sum_{ij}\mathbf{e}_i\mathcal{J}_{ij}\mathbf{e}_j` (0=off, 1=on). With           |
|               |    ``calc_jtensor F`` the ``exchange`` file lines contain ``i j rx ry rz`` followed by the nine tensor |
|               |    elements row by row; with ``calc_jtensor T`` an ordinary scalar exchange file is read and converted |
|               |    to diagonal tensors. Default: ``0``.                                                                |
+---------------+--------------------------------------------------------------------------------------------------------+

The switch ``do_jtensor 1`` allows the exchange data to be read in according to the tensorial representation of the Heisenberg Hamiltonian, as implemented in the Vienna-Budapest SKKR code [Udvardi2003]_ . In this case, the exchange Hamiltonian is defined as

.. math::

  \mathcal{H}_{\mathrm{Tens}} = \sum_{i,j} \mathbf{e}_i \mathcal{J}_{ij} \mathbf{e}_j.

Here, :math:`\mathcal{J}_{ij}=-J_{ij}\mathcal{I} + \mathcal{J}^S_{ij} +  \mathcal{J}^A_{ij}` is a :math:`3 \times 3` tensor (in which :math:`\mathcal{I}` is the unit matrix), the trace of which is equal to the exchange constant as defined in [Udvardi2003]_. 

.. %
.. %\begin{equation}
.. % J_{ij} = \frac{1}{3} \mathrm{Tr}(\mathcal{J}_{ij}).
.. %\end{equation}
.. %

In this formalism, the anti-symmetric part of the tensor are proportional to the components of the DM vector :math:`\mathbf{D}_{ij}` in Eq.~(\ref{DM_ham}), as :math:`D_{ij}^x=\frac{1}{2}(J_{ij}^{yz}-J_{ij}^{zy})`, :math:`D_{ij}^y=\frac{1}{2}(J_{ij}^{xz}-J_{ij}^{zx})` and :math:`D_{ij}^z=\frac{1}{2}(J_{ij}^{xy}-J_{ij}^{yx})`. To read full tensors from the exchange file, set both ``do_jtensor 1`` and ``calc_jtensor F``. Each line of the exchange file then contains the two site numbers :math:`i` and :math:`j`, the coupling vector (interpreted according to ``maptype``, exactly as for the ordinary exchange file), and the nine tensor elements given row by row, :math:`J^{xx}_{ij}, J^{xy}_{ij}, J^{xz}_{ij}, J^{yx}_{ij}, \ldots, J^{zz}_{ij}`. The first two shells of exchange parameters in bcc Fe, described in a simple cubic cell with two atoms (``maptype 1``, ``sym 1``, as in ``examples/Mappings/bccFe-tensor``), then read::

  1 1  0.5 0.5 0.5   1.33767484769984 0.0 0.0   0.0 1.33767484769984 0.0   0.0 0.0 1.33767484769984
  1 1  1.0 0.0 0.0   0.75703576545650 0.0 0.0   0.0 0.75703576545650 0.0   0.0 0.0 0.75703576545650

*NB*: The tensor elements are read in mRy, as for the scalar exchange. With ``do_jtensor 1`` and the default ``calc_jtensor T``, an ordinary (scalar) exchange file is read instead, and each coupling is converted to a diagonal tensor. Random alloys are not supported in the tensorial format.

+---------------+--------------------------------------------------------------------------------------------------------+
|  anisotropy   |    External file for anisotropy strengths and directions.                                              |
+---------------+--------------------------------------------------------------------------------------------------------+

The single-ion, or uniaxial, anisotropy is defined as
   
.. math::

  \mathcal{H}^{\mathrm{U}}_{\mathrm{ani}} = \sum_i K_1^{\mathrm{U}} (\mathbf{e}_i\cdot\mathbf{e}_i)^2 + K_2^{\mathrm{U}} (\mathbf{e}_i\cdot\mathbf{e}_i)^4,

where :math:`K_1` and :math:`K_2` are the strength of the linear and four-fold term along an axis with direction :math:`\mathbf{e}_i`. In a cubic system, one must also define the so-called cubic anisotropy, given by

.. math::

  \mathcal{H}^{\mathrm{C}}_{\mathrm{ani}} = \sum_i K_1^{\mathrm{C}} (m_{i,x}^2m_{i,y}^2 + m_{i,y}^2m_{i,z}^2 + m_{i,z}^2m_{i,x}^2 ) + K_2^{\mathrm{C}} m_{i,x}^2 m_{i,y}^2 m_{i,z}^2,

.. Eq.~(\ref{uniaxial}) or Eq.~(\ref{cubic}), or even both.

where :math:`(m_x, m_y, m_z)=\mathbf{m}`. UppASD is able to read in either uniaxial or cubic anisotropy, or both of them. For bcc Fe, a plausible ``kfile`` might be::

  1   2   -0.020    0.000    0.0    1.0    0.0    0.1
  2   2   -0.020    0.000    0.0    1.0    0.0    0.1   

The first entry lists the atom number, whereas the second entry indicates if the uniaxial (\texttt{1}), cubic (\texttt{2}) or both (\texttt{7}) anisotropies are to be mounted. The second and third entries list the strength of :math:`K_1` and :math:`K_2`, respectively. The fifth to seventh entries indicate the components of the vector :math:`\mathbf{e}_i`. Finally, in the instance of the second entry being set to 7, the final entry indicates the ratio between  :math:`K^{\mathrm{U}}_{\mathrm{ani}}` and  :math:`K^{\mathrm{C}}_{\mathrm{ani}}`.

+---------------+--------------------------------------------------------------------------------------------------------+
|  sym          |    Value: 0-5. Symmetry used to generate equivalent couplings from the ones listed in the interaction  |
|               |    files (0=none, 1=cubic, 2=2D cubic in the :math:`xy` plane, 3=hexagonal, 4=user-defined operations  |
|               |    read from ``sym.mat``, 5=type-specific user-defined operations read from ``sym.mat``, one block per |
|               |    atom type). It does not need to be the true symmetry of the system. Default: ``0``.                 |
+---------------+--------------------------------------------------------------------------------------------------------+

It is also possible to provide symmetry operations manually. This is done by setting ``sym`` to 4 and then create an additional input file
``sym.mat`` containing the number of symmetry operations followed by the operations in matrix form. 
An example of ``sym.mat`` for only inversion symmetry can look like::

  2 
    1.0000   0.0000  0.0000
    0.0000   1.0000  0.0000
    1.0000   0.0000  1.0000
   -1.0000   0.0000  0.0000
    0.0000  -1.0000  0.0000
    0.0000   0.0000 -1.0000

Do not forget the identity operation when using custom symmetry operations. The symmetry operations act on ``exchange`` (including tensorial exchange) and ``bq`` couplings, but not on ``pd``, ``dm`` or ``biqdm`` couplings. Note that the ``sym`` flag only concerns how the program will treat the exchange couplings, it does thus not have to reflect the proper symmetry of the simulated system. Thus, if the exchange interactions given in ``posfile`` are not symmetry reduced, then ``sym`` should be set to :math:`0` even if the system has more symmetry than the identity symmetry.

+---------------+--------------------------------------------------------------------------------------------------------+
|  maptype      |    Value: 1/2/3. Format of the coupling vectors in the interaction files (1=the vector                 |
|               |    :math:`\mathbf{r}_{ij}` in Cartesian or direct coordinates, following ``posfiletype``, 2=the        |
|               |    coupling links site ``i`` with site ``j`` in the unit cell translated by the given number of        |
|               |    lattice vectors, 3=as 2 but using the positions exactly as given in the ``posfile`` (RSPt           |
|               |    convention)). Default: ``1``.                                                                       |
+---------------+--------------------------------------------------------------------------------------------------------+

For *1=coordinates* the coordinates are given in Cartesian or direct coordinates (see ``posfiletype``). For 2 the coordinates of a coupling vector are implicitly given by specifying that the coupling links atom :math:`i` with atom :math:`j` (for an example, see ``dm``).

+----------------+--------------------------------------------------------------------------------------------------------+
|  do_prnstruct  |    Value: integer. Print the geometry and neighbour/coupling information to files, useful for checking |
|                |    that the system is set up correctly (0=off, 1=coordinates ``coord.simid.out`` plus neighbour lists  |
|                |    and coupling strengths ``struct.simid.out`` etc., 2=coordinates only, 4=as 1 plus spin-ice vertex   |
|                |    coordinates, 5=exchange couplings in sparse format). Default: ``0``.                                |
+----------------+--------------------------------------------------------------------------------------------------------+

Useful for checking if the system geometry and couplings are correctly set up.

.. %\litem{do_dip} Flag for enabling dipole-dipole interactions (\emph{0=off}/1=on).




**Hamiltonian: exchange interactions**

.. tabularcolumns:: |l|l|

+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+
|  exchangedlm   |    Value: file name. Second exchange file, same format as ``exchange``, containing couplings for the disordered local moment (DLM)      |
|                |    state. Only used when ``exc_inter Y``.                                                                                               |
+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+
|  jij_scale     |    Value: real. Global scaling factor applied to all Heisenberg exchange couplings after they have been set up. Default: ``1.0``.       |
+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+
|  exc_inter     |    Value: Y/N. Interpolate the exchange between the ordered (``exchange``) and the disordered-local-moment (``exchangedlm``) couplings. |
|                |    For each bond the effective coupling is                                                                                              |
|                |    :math:`\vert{}\mathbf{e}_i\cdot\mathbf{e}_j\vert{}\,J_{ij}+(1-\vert{}\mathbf{e}_i\cdot\mathbf{e}_j\vert{})\,J^{\mathrm{DLM}}_{ij}`.  |
|                |    Default: ``N``.                                                                                                                      |
+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+
|  ea_model      |    Value: T/F. Edwards-Anderson spin-glass model: each exchange coupling is multiplied by a Gaussian random number with zero mean and   |
|                |    width ``ea_sigma`` (keeping :math:`J_{ij}=J_{ji}`). Default: ``F``.                                                                  |
+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+
|  ea_sigma      |    Value: real. Width of the Gaussian distribution used to randomize the exchange couplings when ``ea_model T``. Default: ``1.0``.      |
+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+
|  map_multiple  |    Value: T/F. Allow several couplings with the same bond vector between the same pair of atoms; by default duplicate entries in the    |
|                |    interaction files are merged. Default: ``F``.                                                                                        |
+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+
|  calc_jtensor  |    Value: T/F. With ``do_jtensor 1``: ``T`` builds the exchange tensor from a normal scalar exchange file, ``F`` reads the full         |
|                |    :math:`3\times3` tensors from the exchange file. Default: ``T``.                                                                     |
+----------------+-----------------------------------------------------------------------------------------------------------------------------------------+


**Hamiltonian: anisotropy**

.. tabularcolumns:: |l|l|

+-----------------------------+--------------------------------------------------------------------------------------------------------+
|  do_anisotropy              |    Value: 0/1. Switch the single-ion anisotropy on (1) or off (0). Set automatically to 1 by the       |
|                             |    ``anisotropy`` keyword. Default: ``0``.                                                             |
+-----------------------------+--------------------------------------------------------------------------------------------------------+
|  mult_axis                  |    Value: Y/N. Allow a second anisotropy axis per atom. The ``anisotropy`` file must then contain a    |
|                             |    second block of ``natoms`` lines, in the same format, describing the additional anisotropy.         |
|                             |    Default: ``N``.                                                                                     |
+-----------------------------+--------------------------------------------------------------------------------------------------------+
|  random_anisotropy          |    Value: T/F. Place the anisotropy (from the ``anisotropy`` file) only on randomly chosen sites       |
|                             |    instead of on all atoms; the number of sites is controlled by ``random_anisotropy_density``. Using  |
|                             |    this keyword also sets ``do_anisotropy 1``.                                                         |
+-----------------------------+--------------------------------------------------------------------------------------------------------+
|  random_anisotropy_density  |    Value: real. Controls the number of sites that get an anisotropy when ``random_anisotropy T``:      |
|                             |    :math:`N_{\mathrm{atom}}\times` int(density) random draws are made (sites may be drawn more than    |
|                             |    once).                                                                                              |
+-----------------------------+--------------------------------------------------------------------------------------------------------+


**Hamiltonian: antisymmetric, anisotropic and higher-order couplings**

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  dm_scale     |    Value: real. Global scaling factor applied to all DM vectors after setup. Default: ``1.0``.         |
+---------------+--------------------------------------------------------------------------------------------------------+
|  sa           |    Value: file name. External file with symmetric anisotropic exchange couplings, the symmetric        |
|               |    counterpart of the DM interaction. Each line contains ``i j rx ry rz Gx Gy Gz`` (with ``ichem       |
|               |    jchem`` for random alloys), where :math:`G_x`, :math:`G_y`, :math:`G_z` couple the :math:`yz`,      |
|               |    :math:`zx` and :math:`xy` spin components, respectively.                                            |
+---------------+--------------------------------------------------------------------------------------------------------+
|  sa_scale     |    Value: real. Global scaling factor applied to all symmetric anisotropic (``sa``) couplings after    |
|               |    setup. Default: ``1.0``.                                                                            |
+---------------+--------------------------------------------------------------------------------------------------------+
|  ring         |    Value: file name. External file with four-spin ring exchange couplings. Each line contains ``i j k  |
|               |    l`` followed by the three bond vectors :math:`\mathbf{r}_{ij}`, :math:`\mathbf{r}_{ik}`,            |
|               |    :math:`\mathbf{r}_{il}` (nine reals) and the coupling strength.                                     |
+---------------+--------------------------------------------------------------------------------------------------------+
|  chir         |    Value: file name. External file with three-spin scalar chirality couplings                          |
|               |    :math:`\chi\,\mathbf{e}_i\cdot(\mathbf{e}_j\times\mathbf{e}_k)`. Each line contains ``i j``         |
|               |    followed by two bond vectors (six reals) and the coupling strength (with ``ichem jchem`` after ``i  |
|               |    j`` for random alloys).                                                                             |
+---------------+--------------------------------------------------------------------------------------------------------+
|  fourx        |    Value: file name. External file with scalar four-site couplings, in the same format as the ``chir`` |
|               |    file. Note: this keyword is read, but currently has no effect in the code.                          |
+---------------+--------------------------------------------------------------------------------------------------------+


**Hamiltonian: dipolar interactions and demagnetization**

.. tabularcolumns:: |l|l|

+--------------------+--------------------------------------------------------------------------------------------------------+
|  do_dip            |    Value: 0/1/2/3. Dipole-dipole interaction (0=off, 1=brute-force summation over all pairs,           |
|                    |    2=macrocell approximation, 3=FFT-based convolution, which requires compilation with FFTW or MKL).   |
|                    |    Requires the lattice constant ``alat`` in metres. Default: ``0``.                                   |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  print_dip_tensor  |    Value: Y/N. Write the dipole-dipole interaction tensor to ``dip_tensor.simid.out`` (lines ``i j mu  |
|                    |    nu Q``). Works for ``do_dip`` 1 and 2. Default: ``N``.                                              |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  qdip_files        |    Value: file name. File from which the dipole-dipole tensor is read when ``read_dipole Y``, in the   |
|                    |    format written by ``print_dip_tensor``. Default: ``qdip_file``.                                     |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  read_dipole       |    Value: Y/N. Read the dipole-dipole tensor from the file given by ``qdip_files`` instead of          |
|                    |    calculating it (``do_dip`` 1 or 2). Default: ``N``.                                                 |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  prn_dip_subset    |    Value: Y/N. With ``do_dip 2`` (macrocells), calculate and print the macrocell dipolar field for a   |
|                    |    subset of cells listed in ``dip_file``, written to ``crop_field.simid.out``. Default: ``N``.        |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  dip_file          |    Value: file name. File with the indices of the macrocells (one per line) for which the dipolar      |
|                    |    field is printed when ``prn_dip_subset Y``. Default: ``dip_file.dat``.                              |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  do_ewald          |    Value: Y/N. Intended to switch on Ewald summation of the dipolar interaction. Note: this keyword is |
|                    |    read, but currently has no effect in the code. Default: ``N``.                                      |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  ewald_alpha       |    Value: real. Ewald convergence parameter :math:`\alpha` for the (currently unused) Ewald summation. |
|                    |    Default: ``0.0``.                                                                                   |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  rmax_ewald        |    Value: three integers. Real-space cutoff (number of cells in each direction) for the (currently     |
|                    |    unused) Ewald summation. Default: ``0 0 0``.                                                        |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  kmax_ewald        |    Value: three integers. Reciprocal-space cutoff for the (currently unused) Ewald summation. Default: |
|                    |    ``0 0 0``.                                                                                          |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  demag             |    Value: Y/N. Add a simple mean-field demagnetizing field,                                            |
|                    |    :math:`\mathbf{B}_{\mathrm{dem}}=-\mu_0\mathbf{M}`, computed from the average magnetization of each |
|                    |    ensemble and applied along the directions enabled by ``demag_x``, ``demag_y`` and ``demag_z``. The  |
|                    |    volume per atom must be given with ``demag_vol``. Default: ``N``.                                   |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  demag_vol         |    Value: real (m^3). Volume per atom used to convert the average moment to a magnetization for the    |
|                    |    demagnetizing field (``demag Y``). Default: ``0.0``.                                                |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  demag_x           |    Value: Y/N. Apply the demagnetizing field along :math:`x` (``demag Y``). Default: ``N``.            |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  demag_y           |    Value: Y/N. Apply the demagnetizing field along :math:`y` (``demag Y``). Default: ``N``.            |
+--------------------+--------------------------------------------------------------------------------------------------------+
|  demag_z           |    Value: Y/N. Apply the demagnetizing field along :math:`z` (``demag Y``). Default: ``N``.            |
+--------------------+--------------------------------------------------------------------------------------------------------+


**Hamiltonian: induced moments**

.. tabularcolumns:: |l|l|

+------------------+--------------------------------------------------------------------------------------------------------+
|  ind_mom_flag    |    Value: Y/N. Treat some moments as induced, following the linear-response approach of Polesya *et    |
|                  |    al.* (PRB 82, 214409). The magnitude and direction of the induced moments are determined by their   |
|                  |    nearest-neighbour fixed moments. The ``momfile`` must contain an extra last column with 1 for       |
|                  |    induced and 0 for normal moments. Default: ``N``.                                                   |
+------------------+--------------------------------------------------------------------------------------------------------+
|  ind_mom_type    |    Value: 1/2. Monte Carlo treatment of induced moments (1=both normal and induced moments are         |
|                  |    trial-flipped and the induced magnitudes are renormalized from the susceptibility, 2=only the       |
|                  |    normal moments are flipped and the induced moments are recalculated from their neighbours).         |
|                  |    Default: ``1``.                                                                                     |
+------------------+--------------------------------------------------------------------------------------------------------+
|  ind_tol         |    Value: real. Tolerance used when identifying the nearest-neighbour shell of the induced moments     |
|                  |    from the exchange coupling vectors. Default: ``0.001``.                                             |
+------------------+--------------------------------------------------------------------------------------------------------+
|  renorm_coll     |    Value: Y/N. Intended to force a collinear first calculation of the susceptibility of the induced    |
|                  |    moments. Note: this keyword is read, but currently has no effect in the code. Default: ``N``.       |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_prn_induced  |    Value: Y/N. Print extra information about the induced moments (moments, neighbour averages and      |
|                  |    susceptibilities) to ``ind_moment.simid.out``. Default: ``N``.                                      |
+------------------+--------------------------------------------------------------------------------------------------------+
|  ind_step        |    Value: integer. Number of time steps between samplings of the induced-moment information            |
|                  |    (``do_prn_induced Y``). Default: ``1000``.                                                          |
+------------------+--------------------------------------------------------------------------------------------------------+
|  ind_buff        |    Value: integer. Number of samplings of the induced-moment information buffered before writing to    |
|                  |    file (``do_prn_induced Y``). Default: ``10``.                                                       |
+------------------+--------------------------------------------------------------------------------------------------------+


General simulation parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  do_ralloy    |    Flag to set if a random alloy is being simulated (*0=off*/1=on).                                    |
+---------------+--------------------------------------------------------------------------------------------------------+
|  aunits       |    Implement atomic units, *i.e.* set :math:`k_B`, :math:`\hbar`, ... :math:`=1` (Y/*N*). If this is   |
|               |    switched on, the ``timestep`` in SD mode should be roughly :math:`0.1J_{ij}`.                       |
+---------------+--------------------------------------------------------------------------------------------------------+
|  sdealgh      |    Value: integer. Solver for the stochastic LLG equation (1=semi-implicit midpoint (Mentink),         |
|               |    2=single-point Heun, 3=Heun, 4=predictor-corrector Heun, 5=Depondt-Mertens, 6=semi-implicit         |
|               |    midpoint with fixed-point iteration, 7=semi-implicit spherical midpoint, 11=predictor-corrector     |
|               |    solver for the inertial LLG (LLG+I) equation, 21/22=implicit/spherical-implicit midpoint with       |
|               |    fixed-point iteration for spin-lattice dynamics ``mode R``). Also used for the initial phase unless |
|               |    ``ipsdealgh`` is given. Default: ``1``.                                                             |
+---------------+--------------------------------------------------------------------------------------------------------+
|  mensemble    |    Number of ensembles to simulate. The default value is 1, but this may be increased to improve       |
|               |    statistics, especially if investigating laterally confined systems, such as finite clusters or      |
|               |    other low-dimensional systems.                                                                      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  tseed        |    Random number seed for the stochastic field simulating the fluctuations due to temperature. Default |
|               |    value is 1.                                                                                         |
+---------------+--------------------------------------------------------------------------------------------------------+
|  do_sortcoup  |    Value: Y/N. Sort the neighbour lists and couplings of each atom by distance (``Y``\ =yes,           |
|               |    ``N``\ =no). Needed when only the nearest neighbours should be used, e.g. for the polarization      |
|               |    (``do_pol``). Can be slow for long-range interactions. Default: ``N``.                              |
+---------------+--------------------------------------------------------------------------------------------------------+



**Further keywords**

.. tabularcolumns:: |l|l|

+---------------------+--------------------------------------------------------------------------------------------------------+
|  ipsdealgh          |    Value: integer. SDE solver for the initial phase (same options as ``sdealgh``). If not given, the   |
|                     |    measurement-phase solver ``sdealgh`` is used. Default: ``-1``.                                      |
+---------------------+--------------------------------------------------------------------------------------------------------+
|  llg                |    Value: integer. Form of the equation of motion used to set the thermal noise amplitude (0=LL,       |
|                     |    1=LLG, 2=LL with two damping parameters, 3=LLG with two damping parameters, 4/5=LL/LLG with two     |
|                     |    dampings but fluctuations from one damping, 6/7=LL/LLG with one damping). Options 2 and 3 use       |
|                     |    ``damping2`` and average fields per heat bath. Default: ``1``.                                      |
+---------------------+--------------------------------------------------------------------------------------------------------+
|  perp               |    Value: Y/N. If ``Y``, the component of the effective field parallel to each moment is removed       |
|                     |    before the spin dynamics update, keeping only the torque-generating perpendicular part. Default:    |
|                     |    ``N``.                                                                                              |
+---------------------+--------------------------------------------------------------------------------------------------------+
|  compensate_drift   |    Value: 0/1. If 1, the Gaussian random numbers used for the stochastic field are shifted so that     |
|                     |    their mean over each atom type (sublattice) is exactly zero, removing net drift from the thermal    |
|                     |    noise. Default: ``0``.                                                                              |
+---------------------+--------------------------------------------------------------------------------------------------------+
|  real_time_measure  |    Value: Y/N. If ``Y``, the first column of time-resolved output files gives the simulation time in   |
|                     |    seconds (step times ``timestep``) instead of the step number. Default: ``N``.                       |
+---------------------+--------------------------------------------------------------------------------------------------------+


Initialization parameters
^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  initmag      |    Value: integer. Initial configuration of the magnetic moments (1=random directions, 2=random within |
|               |    a cone set by ``theta0``/``phi0`` or ``mavg0``, 3=directions from the ``momfile``, 4=read from      |
|               |    ``restartfile``, 5=random Ising configuration, each moment parallel or antiparallel to its          |
|               |    ``momfile`` direction, 6=GNEB: first and last ensemble from ``momfile_i``/``momfile_f``, 7=GNEB:    |
|               |    all images read from ``restartfile``, 8=\ ``momfile`` directions modulated by a spin spiral defined |
|               |    by ``initpropvec``, ``initrotvec`` and ``initrotang``). Default: ``4``.                             |
+---------------+--------------------------------------------------------------------------------------------------------+
|  restartfile  |    External file containing stored snapshot from previous simulation (used when initmag=4). The format |
|               |    coincides with the format of the output file ``restart.simid.out``.                                 |
+---------------+--------------------------------------------------------------------------------------------------------+
|  mseed        |    Value: integer. Seed for the random numbers used when introducing initial excitations with          |
|               |    ``initexc`` (vacancies or two-magnon Raman flips). Default: ``1``.                                  |
+---------------+--------------------------------------------------------------------------------------------------------+
|  theta0       |    If ``initmag`` 2, the magnetic moments are randomly distributed in a cone prescribed by this angle, |
|               |    and ``phi0``. Set to 0 by default.                                                                  |
+---------------+--------------------------------------------------------------------------------------------------------+
|  phi0         |    Cone angle for ``initmag`` 2. Set to 0 by default.                                                  |
+---------------+--------------------------------------------------------------------------------------------------------+
|  roteul       |    Perform global rotation of magnetization. Set to 0 by default.                                      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  rotang       |    Euler angles describing the rotation if ``roteul`` 1.                                               |
+---------------+--------------------------------------------------------------------------------------------------------+
|  initexc      |    Perform initial excitation of the spin system (*N=none*}, I=Vacancies, R=Two magnon Raman           |
|               |    scattering).                                                                                        |
+---------------+--------------------------------------------------------------------------------------------------------+
|  initconc     |    Concentration of vacancies or two magnon spin scattering.                                           |
+---------------+--------------------------------------------------------------------------------------------------------+
|  initneigh    |    eighbour index referring to the list of neighbours for Heisenberg exchange. Determines which spins  |
|               |    to swap in two magnon spin scattering.                                                              |
+---------------+--------------------------------------------------------------------------------------------------------+



**Further keywords**

.. tabularcolumns:: |l|l|

+-----------------+--------------------------------------------------------------------------------------------------------+
|  moments        |    Value: integer N followed by N lines. Gives the magnetic moments inline in ``inpsd.dat`` instead of |
|                 |    in a ``momfile``. The keyword is followed by the number of atoms :math:`N` and :math:`N` lines      |
|                 |    ``site chem moment mx my mz`` (magnitude in :math:`\mu_B` and direction, which is normalized).      |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  mavg0          |    Value: real. Target average magnetization for ``initmag 2``. If set to a value :math:`\geq 0`, the  |
|                 |    cone angles are chosen automatically as :math:`\phi_0=2\pi` and :math:`\theta_0=2\arccos(m_{avg})`, |
|                 |    overriding ``theta0`` and ``phi0``. Default: ``-1.0``.                                              |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  initpropvec    |    Value: three reals. Propagation vector of the spin spiral used with ``initmag 8``, given in units   |
|                 |    of the reciprocal lattice vectors. The rotation angle of each moment is                             |
|                 |    :math:`\mathbf{q}\cdot\mathbf{r}_i` plus ``initrotang``. Default: ``0 0 0``.                        |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  initrotvec     |    Value: three reals. Rotation axis (normalized internally) around which the ``momfile`` directions   |
|                 |    are rotated to form the spin spiral for ``initmag 8``. Default: ``1 0 0``.                          |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  initrotang     |    Value: real (degrees). Phase offset in degrees added to the rotation angle of the spin spiral for   |
|                 |    ``initmag 8``. Default: ``0.0``.                                                                    |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_fixed_mom   |    Value: Y/N. Keep selected moments fixed during the simulation. The ``momfile`` then needs an extra  |
|                 |    column (after the direction, and after the g-factor if ``set_landeg 1``) with 1 for moments that    |
|                 |    are kept fixed and 0 for moments that evolve. Default: ``N``.                                       |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_mom_legacy  |    Value: Y/N. Use the legacy file format (no header, step on the first line) for reading and writing  |
|                 |    restart files and moment trajectories. With ``N`` the current format with a 7-line header is used.  |
|                 |    Default: ``N``.                                                                                     |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  read_ovf       |    Value: Y/N. Read the restart file (``initmag 4``) in the OVF format instead of the UppASD restart   |
|                 |    format. Requires that UppASD is compiled with OVF support. Default: ``N``.                          |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  prn_ovf        |    Value: Y/N. Intended to switch on output of spin configurations in the OVF format. Note: this       |
|                 |    keyword is read, but currently has no effect in the code. Default: ``N``.                           |
+-----------------+--------------------------------------------------------------------------------------------------------+


Initial phase parameters
^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  ip_mode      |    Value: character. Mode for the initial (equilibration) phase (``N``\ =none, ``S``\ =spin dynamics,  |
|               |    ``M``\ =Metropolis Monte Carlo, ``H``\ =heat-bath Monte Carlo, ``I``\ =Ising, ``D``\ =Glauber,      |
|               |    ``L``\ =spin-ice loop, ``E``\ =Wang-Landau warm-up, ``R``\ =spin-lattice dynamics, ``X``\ =parallel |
|               |    tempering, ``SX``\ =parallel tempering seeded with spin-spiral, random and FM states,               |
|               |    ``Q``/``Y``/``Z``\ =single-q/three-q/cubic spin-spiral minimization, ``G``\ =energy minimization).  |
|               |    Default: ``N``.                                                                                     |
+---------------+--------------------------------------------------------------------------------------------------------+
|  ip_temp      |    Temperature for initial phase run if Monte Carlo (``ip_mode`` M or H).                              |
+---------------+--------------------------------------------------------------------------------------------------------+
|  ip_hfield    |    External applied field (in units of Tesla) for initial phase run, given in Cartesian coordinates,   |
|               |    *e.g.* ``hfield   1.0   0.0   0.0``.                                                                |
+---------------+--------------------------------------------------------------------------------------------------------+
|  ip_mcnstep   |    Number of Monte Carlo sweeps (MCS) over the system if ip_mode=M or H.                               |
+---------------+--------------------------------------------------------------------------------------------------------+
|  ip_nphase    |    Number of initial phases to be done with SD.                                                        |
+---------------+--------------------------------------------------------------------------------------------------------+

This must be followed by ``ip_nphase`` lines containing number of steps, temperature, timestep and damping for each phase. An example (for an initialization with the temperature decreasing from 300 K to 10 K) can look like::

  ip_nphase 3
  20000 300.0 1.0d-16  0.1
  20000 100.0 1.0d-16  0.1
  30000 010.0 1.0d-16  0.1

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  ip_mcanneal  |    Number of initial phases to be done with MC.                                                        |
+---------------+--------------------------------------------------------------------------------------------------------+

This must be followed by ``ip_mcanneal`` lines containing number of steps and temperature for each phase. An example (for an initialization with the temperature decreasing from 300 K to 10 K) can look like::

  ip_mcanneal 3
  20000 300.0
  20000 100.0 
  30000 010.0 



**Further keywords**

.. tabularcolumns:: |l|l|

+----------------------+--------------------------------------------------------------------------------------------------------+
|  ip_damping2         |    Value: real. Second damping parameter for the initial phase, used with the two-damping equations of |
|                      |    motion (``llg`` 2-5). Default: ``0.0``.                                                             |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  do_site_ip_damping  |    Value: Y/N. If ``Y``, use site-dependent damping in a spin-dynamics initial phase (``ip_mode S``),  |
|                      |    read from ``ip_dampfile``. Default: ``N``.                                                          |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  ip_dampfile         |    Value: file name. File with site-dependent damping for the initial phase (``do_site_ip_damping      |
|                      |    Y``). It contains two damping values per line (damping, damping2): NA lines (one per atom in the    |
|                      |    cell) for each of the ``ip_nphase`` phases, phase by phase. For random alloys, one line per         |
|                      |    site/chemical component entry per phase.                                                            |
+----------------------+--------------------------------------------------------------------------------------------------------+


Measurement phase parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  mode         |    Value: character. Simulation mode for the measurement phase (``S``\ =spin dynamics,                 |
|               |    ``M``\ =Metropolis Monte Carlo, ``H``\ =heat-bath Monte Carlo, ``I``\ =Ising Monte Carlo,           |
|               |    ``D``\ =Glauber Monte Carlo, ``W``\ =Wolff cluster Monte Carlo, ``L``\ =spin-ice loop Monte Carlo,  |
|               |    ``E``\ =Wang-Landau, ``B``\ =lightweight SD driver, ``P``\ =lattice dynamics, ``R``\ =spin-lattice  |
|               |    dynamics, ``Q``\ =spin-spiral minimization, ``G``\ =GNEB, ``MS``\ =multiscale). Default: ``S``.     |
+---------------+--------------------------------------------------------------------------------------------------------+
|  temp         |    Temperature for measurement phase.                                                                  |
+---------------+--------------------------------------------------------------------------------------------------------+
|  hfield       |    External applied field (in units of Tesla) for measurement phase.                                   |
+---------------+--------------------------------------------------------------------------------------------------------+
|  mcnstep      |    Number of Monte Carlo sweeps (MCS) over the system if mode=M or H.                                  |
+---------------+--------------------------------------------------------------------------------------------------------+
|  damping      |    Damping parameter :math:`\alpha` for SD measurement phase. Default value is 0.05.                   |
+---------------+--------------------------------------------------------------------------------------------------------+
|  timestep     |    Time step between SD iterations. Unless ``aunits Y``, this should typically be set to a value       |
|               |    between :math:`10^{-17}` and :math:`10^{-15}` seconds, depending on the system and SDE solver.      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  relaxtime    |    Relaxation time in LLG+I equation (if sdealgh=11).                                                  |
+---------------+--------------------------------------------------------------------------------------------------------+
|  do_bpulse    |    Value: integer. Time-dependent or site-dependent external field (0=none, 1=pulse with exponential   |
|               |    rise and decay, 2=Gaussian pulse, 3=polynomial-exponential pulse, 4=square pulse, 5=local field per |
|               |    unit-cell atom from ``locfield``, 6=site-dependent field for all atoms from ``siteatomfield``).     |
|               |    Pulse shapes 1-4 are read from ``bpulsefile``. Default: ``0``.                                      |
+---------------+--------------------------------------------------------------------------------------------------------+



**Further keywords**

.. tabularcolumns:: |l|l|

+-------------------+--------------------------------------------------------------------------------------------------------+
|  nstep            |    Value: integer. Number of time steps in a spin-dynamics (or spin-lattice/lattice dynamics)          |
|                   |    measurement phase. Default: ``1``.                                                                  |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  damping2         |    Value: real. Second damping parameter for the measurement phase, used with the two-damping          |
|                   |    equations of motion (``llg`` 2-5). Default: ``0.0``.                                                |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_site_damping  |    Value: Y/N. If ``Y``, use site-dependent damping in the measurement phase (``mode S`` or ``R``),    |
|                   |    read from ``mp_dampfile``. Default: ``N``.                                                          |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  mp_dampfile      |    Value: file name. File with site-dependent damping for the measurement phase (``do_site_damping     |
|                   |    Y``): NA lines (one per atom in the cell) with two values each, damping and damping2. For random    |
|                   |    alloys, one line per site/chemical component entry.                                                 |
+-------------------+--------------------------------------------------------------------------------------------------------+


Parameters for measuring of observables
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Typically the measurement of each observable is controlled by two parameters in a combination as follows; ``do_observable`` that enables the measurement and ``observable_step`` that determines the frequency of the measurements. Here the ``observable`` should be replaced by the internal name of the wanted quantity i.e. ``do_avrg`` and ``avrg_step`` for the average magnetization.

.. tabularcolumns:: |l|l|

+------------------+--------------------------------------------------------------------------------------------------------+
|  plotenergy      |    Flag to enable the calculation of the energy of the system projected to the different components of |
|                  |    the Hamiltonian. ``{0=off}/1=on``)                                                            .     |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_avrg         |    Sample and print average magnetization, and its higher order moments. ``Y/N``                       |
+------------------+--------------------------------------------------------------------------------------------------------+
|  avrg_step       |    Number of time steps between sampling of averages. Set to 100 by default.                           |
+------------------+--------------------------------------------------------------------------------------------------------+
|  avrg_buff       |    Number of samplings of averages to buffer between printing to file. Set to 10 by default.           |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_proj_avrg    |    Sample and print type (*i.e*. sublattice) projected average moments. (``Y/N/A``).                   |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_projch_avrg  |    Sample and print chemical (*i.e.*} sublattice) projected average moments (``Y/N/A``).               |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_cumu         |    Sample cumulants (Y/N). Automatically enabled for Monte Carlo simulations.                          |
+------------------+--------------------------------------------------------------------------------------------------------+
|  cumu_step       |    Value: integer. Number of time steps (or MC sweeps) between samplings of the cumulants. Default:    |
|                  |    ``50``.                                                                                             |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_tottraj      |    Value: Y/N. Sample and print the moments of all atoms (full trajectory) to ``moment.simid.out``.    |
|                  |    Can produce large files. Default: ``N``.                                                            |
+------------------+--------------------------------------------------------------------------------------------------------+
|  tottraj_step    |    Number of time steps between samplings of moments. Set to 1000 by default.                          |
+------------------+--------------------------------------------------------------------------------------------------------+
|  tottraj_buff    |    Number of samplings of moments to buffer between printing to file. Set to 10 by default.            |
+------------------+--------------------------------------------------------------------------------------------------------+
|  ntraj           |    Number of individual trajectories to sample and print. Followed by ``ntraj`` lines describing atoms |
|                  |    to sample, time step between samples and steps to buffer. Set to 0 by default.                      |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_pol          |    Sample and print average ferroelectric polarization (Y/N) according to the expression               |
|                  |    :math:`P\propto \gamma\sum_{i,j}\hat{\mathbf{e}}_{ij}\times(\mathbf{m}_i\times\mathbf{m}_j)`. Uses  |
|                  |    the neighbour lists set up for exchange but here the sum is performed up to a threshold             |
|                  |    ``max_pol_nn``. For this construction to work, it is important to set the flag ``do_sortcoup N``.   |
+------------------+--------------------------------------------------------------------------------------------------------+
|  max_pol_nn      |    Number of neighbours to use when evaluating the polarization.                                       |
+------------------+--------------------------------------------------------------------------------------------------------+
|  pol_step        |    Number of time steps between sampling of polarization averages. Set to 100 by default.              |
+------------------+--------------------------------------------------------------------------------------------------------+
|  pol_buff        |    Number of samplings of polarization averages to buffer between printing to file. Set to 10 by       |
|                  |    default.                                                                                            |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_stiffness    |    Calculation of spin-wave stiffness (and tensor) and micromagnetic exchange constant (Y/N).          |
+------------------+--------------------------------------------------------------------------------------------------------+
|  eta_min         |    Lowest value of auxiliary convergence parameter in stiffness calculation (recommended around 6-8)   |
+------------------+--------------------------------------------------------------------------------------------------------+
|  eta_max         |    Largest value of auxiliary convergence parameter in stiffness calculation (recommended around       |
|                  |    10-12)                                                                                              |
+------------------+--------------------------------------------------------------------------------------------------------+
|  alat            |    Lattice constant (in m) for calculation of exchange stiffness                                       |
+------------------+--------------------------------------------------------------------------------------------------------+



**Averages, cumulants, energies and trajectories**

.. tabularcolumns:: |l|l|

+----------------+--------------------------------------------------------------------------------------------------------+
|  do_cumu_proj  |    Value: Y/N. Sample Binder cumulant, susceptibility and specific heat projected on each atom type.   |
|                |    Default: ``N``.                                                                                     |
+----------------+--------------------------------------------------------------------------------------------------------+
|  cumu_buff     |    Value: integer. Number of cumulant samplings buffered between writes to file. Default: ``10``.      |
+----------------+--------------------------------------------------------------------------------------------------------+
|  logsamp       |    Value: Y/N. If ``Y``, use logarithmic sampling in time: measurements are performed only at steps    |
|                |    where :math:`\lfloor 10\ln n\rfloor` increases, giving denser sampling at early times. Default:     |
|                |    ``N``.                                                                                              |
+----------------+--------------------------------------------------------------------------------------------------------+


**Fields, torques and local frequencies**

.. tabularcolumns:: |l|l|

+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_thermfield    |    Value: Y/N. Sample and print the site-resolved stochastic (thermal) field to                        |
|                   |    ``thermfields.simid.out``. Default: ``N``.                                                          |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  thermfield_step  |    Value: integer. Number of time steps between samplings of the thermal field. Default: ``1000``.     |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  thermfield_buff  |    Value: integer. Number of thermal-field samplings buffered between writes to file. Default: ``10``. |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_prn_beff      |    Value: Y/N. Sample and print the site-resolved total field (effective plus thermal field) to        |
|                   |    ``befftot.simid.out``. Default: ``N``.                                                              |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  beff_step        |    Value: integer. Number of time steps between samplings of the total effective field. Default:       |
|                   |    ``1000``.                                                                                           |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  beff_buff        |    Value: integer. Number of effective-field samplings buffered between writes to file. Default:       |
|                   |    ``10``.                                                                                             |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_prn_binteff   |    Value: Y/N. Sample and print the site-resolved internal field from the spin Hamiltonian, together   |
|                   |    with the field from the mixed spin-lattice Hamiltonian, to ``bintefftot.simid.out``. Default:       |
|                   |    ``N``.                                                                                              |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  binteff_step     |    Value: integer. Number of time steps between samplings of the internal field. Default: ``1000``.    |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  binteff_buff     |    Value: integer. Number of internal-field samplings buffered between writes to file. Default:        |
|                   |    ``10``.                                                                                             |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_prn_torques   |    Value: Y/N. Sample and print site-resolved torques to ``torques.simid.out``: the sum of             |
|                   |    precessional and damping torques from the effective field and, separately, from the thermal field.  |
|                   |    Default: ``N``.                                                                                     |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  torques_step     |    Value: integer. Number of time steps between samplings of the torques. Default: ``1000``.           |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  torques_buff     |    Value: integer. Number of torque samplings buffered between writes to file. Default: ``10``.        |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_larmor_loc    |    Value: Y/N. Sample and print the local precession (Larmor) frequency of each atom, given by the     |
|                   |    field component perpendicular to the moment, to ``larmor_loc.simid.out``. Default: ``N``.           |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_larmor_dos    |    Value: Y/N. Sample the local precession frequencies and print their histogram (density of states,   |
|                   |    energies in meV) to ``larmor_dos.simid.out``. Default: ``N``.                                       |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  larm_step        |    Value: integer. Number of time steps between samplings of the Larmor frequencies. Default:          |
|                   |    ``1000``.                                                                                           |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  larm_buff        |    Value: integer. Number of Larmor-frequency samplings buffered between writes to file. Default:      |
|                   |    ``10``.                                                                                             |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  larm_dos_size    |    Value: integer. Number of bins in the histogram of Larmor frequencies (``do_larmor_dos Y``).        |
|                   |    Default: ``1000``.                                                                                  |
+-------------------+--------------------------------------------------------------------------------------------------------+


**Topology, polarization, currents and spin temperature**

.. tabularcolumns:: |l|l|

+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  skyno              |    Value: Y/N/T. Calculate the topological (skyrmion) number and print it to ``sknumber.simid.out`` (``Y``\ =from |
|                     |    finite-difference gradients of the magnetization, ``T``\ =from a triangulation of the lattice, ``N``\ =off).   |
|                     |    Intended for 2D systems. Default: ``N``.                                                                       |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  skyno_step         |    Value: integer. Number of time steps between samplings of the topological number. Default: ``100``.            |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  skyno_buff         |    Value: integer. Number of topological-number samplings buffered between writes to file. Default: ``10``.       |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  do_proj_skyno      |    Value: Y/N. Also calculate the topological number projected on each atom type, printed to                      |
|                     |    ``proj_sknumber.<type>.simid.out``. Default: ``N``.                                                            |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  do_skyno_den       |    Value: Y/N. Also calculate the site-resolved topological charge density, printed to ``dens_skynum.simid.out``. |
|                     |    Default: ``N``.                                                                                                |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  do_skyno_cmass     |    Value: Y/N. Also calculate the centre of mass of the topological charge density, printed to                    |
|                     |    ``cmass_skynum.simid.out``. Automatically sets ``do_skyno_den Y``. Default: ``N``.                             |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  do_loc_pol         |    Value: Y/N. With ``do_pol Y``, also compute the site-resolved local polarization, printed at the end of the    |
|                     |    run to ``prestart.simid.out``. Default: ``N``.                                                                 |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  do_chiral          |    Value: Y/N. With ``do_pol Y``, also compute the site-resolved vector spin chirality :math:`\sum_j              |
|                     |    \mathbf{m}_i\times\mathbf{m}_j`, printed at the end of the run to ``crestart.simid.out``. Default: ``N``.      |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  do_currents        |    Value: Y/N. Calculate magnon and heat (energy) currents for non-equilibrium simulations, printed to            |
|                     |    ``magnon_curr.simid.out``, ``heat_curr.simid.out``, ``heat_curr2.simid.out`` and ``psi_data.simid.out``.       |
|                     |    Default: ``N``.                                                                                                |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  current_step       |    Value: integer. Number of time steps between samplings of the currents. Default: ``100``.                      |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  current_buff       |    Value: integer. Number of current samplings buffered between writes to file. Default: ``10``.                  |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  quantization_axis  |    Value: integer. Quantization axis used to construct the complex spin variable :math:`\psi` in the current      |
|                     |    calculation (1=x, 2=y, 3=z). Default: ``1``.                                                                   |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  do_spintemp        |    Value: Y/N. Calculate the spin temperature from the moments and effective fields,                              |
|                     |    :math:`T_s=\mu_B\sum\vert{}\mathbf{m}_i\times\mathbf{B}_i\vert{}^2/(2k_B\sum\mathbf{m}_i\cdot\mathbf{B}_i)`,   |
|                     |    and print it with running averages to ``spintemp.simid.out``. Default: ``N``.                                  |
+---------------------+-------------------------------------------------------------------------------------------------------------------+
|  spintemp_step      |    Value: integer. Number of time steps between samplings of the spin temperature. Default: ``100``.              |
+---------------------+-------------------------------------------------------------------------------------------------------------------+


**Exchange stiffness**

.. tabularcolumns:: |l|l|

+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_dm_stiffness  |    Value: Y/N. Together with ``do_stiffness Y``, also calculate the DMI spiralization (DM stiffness)   |
|                   |    tensor. Default: ``N``.                                                                             |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  prn_j0_matrix    |    Value: Y/N. With ``do_stiffness Y``, also print the full site-resolved :math:`J_0` matrix (NA x NA, |
|                   |    in meV) to the micromagnetic output file. Default: ``N``.                                           |
+-------------------+--------------------------------------------------------------------------------------------------------+


Parameters for measuring of correlation functions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
.. %spin wave sampling and correlations

.. tabularcolumns:: |l|l|

+---------------+----------------------------------------------------------------------------------------------------------+
|  do_sc        |    Value: character (N/C/Q/T/Y). Sampling of spin correlation functions (``C``\ =static correlation      |
|               |    :math:`G(\mathbf{r})` and :math:`S(\mathbf{q})`, sampled every ``sc_sep`` steps, ``Q``\ =dynamical    |
|               |    structure factor :math:`S(\mathbf{q},\omega)` written to ``sqw.<simid>.out`` together with the magnon |
|               |    DOS ``swdos.<simid>.out``, ``T``\ =time-resolved :math:`S(\mathbf{q},t)` written to                   |
|               |    ``sqt.<simid>.out``, ``Y``\ =all of these, ``N``\ =no). The q-points are set by ``qpoints``/``qfile`` |
|               |    and the time sampling by ``sc_step`` and ``sc_nstep``. Default: ``N``.                                |
+---------------+----------------------------------------------------------------------------------------------------------+

.. math::

  C^k (\mathbf{r}-\mathbf{r'},t) = \langle m^k_{\mathbf{r}}(t) m^k_{\mathbf{r'}}(0) \rangle - \langle m^k_{\mathbf{r}}(t) \rangle \langle m^k_{\mathbf{r'}}(0) \rangle,
  \label{eqn:cf}

where the angular brackets signify an ensemble average and :math:`k` the Cartesian component. The dynamical structure factor is then obtained by Fourier transforming :math:`C(\mathbf{r},t)` as
  
.. math::

  S^k(\mathbf{q},\omega) = \frac{1}{\sqrt{2\pi}N} \sum_{\mathbf{r},\mathbf{r'}} e^{i\mathbf{q}\cdot(\mathbf{r}-\mathbf{r'})} \int_{-\infty}^{\infty} e^{i\omega t} C^k (\mathbf{r}-\mathbf{r'},t) dt,

and this function describes the energy dispersion for excited spin waves present in the simulated system [Bergman2010]_. If the flag is set to C, the static correlation function :math:`G(\mathbf{r})` and its Fourier transform :math:`S(\mathbf{q})` are measured. By locating the maximum of :math:`S(\mathbf{q})`, the ordering vector of the simulated system can be determined. In this case it is important to have a ``qfile`` that includes :math:`\mathbf{q}` -vectors in the whole Brillouin zone.

.. %By default, both $S(\mathbf{q},\omega)$ and $S(\mathbf{q},t)$ are written to files but if only one of these correlation functions is %wanted, a selective printing can be obtained by giving the values \rkeyword{do_sc} = W or T, instead of the normal choice of %\rkeyword{do_sc} = Y. 

In order to obtain a useful :math:`S(\mathbf{q},\omega)` measurement, it is important to understand the sampling of the function that is determined by ``sc_nstep``, ``sc_step``, and ``timestep``.

.. tabularcolumns:: |l|l|

+----------------+--------------------------------------------------------------------------------------------------------+
|  do_sc_proj    |    Flag to determine if type projected spin correlation should be analyzed (Q=yes, C=G(r), *N=no*)     |
+----------------+--------------------------------------------------------------------------------------------------------+
|  do_sc_projch  |    Value: character (N/C/Q/T/Y). As ``do_sc_proj`` but projected on chemical types (for random         |
|                |    alloys); output files ``sqw_projch.<i>.<j>.<simid>.out`` etc. Default: ``N``.                       |
+----------------+--------------------------------------------------------------------------------------------------------+
|  do_qt_traj    |    Value: Y/N. Intended to write the time evolution of the equal-time structure factor                 |
|                |    :math:`S(\mathbf{q})`. Note: this keyword is read, but currently has no effect in the code.         |
|                |    Default: ``N``.                                                                                     |
+----------------+--------------------------------------------------------------------------------------------------------+

This works only if ``do_sc C``. The function :math:`S(\mathbf{q})` is sampled every ``sc_sep`` time step and can give insight in the phase transitions in systems with more than one magnetic order parameter. Suggested use is to first determine the magnetic phase diagram and the associated ordering vectors by sampling :math:`S(\mathbf{q})` (as described above).
The order parameters can then be specified in a ``qpoints`` file and followed in simulations where the systems is driven out of equilibrium by an external perturbation in form of an applied magnetic field, a heat pulse or a two-magnon Raman scattering excitation.

.. tabularcolumns:: |l|l|

+-----------------+--------------------------------------------------------------------------------------------------------+
|  sc_nstep       |    Number of steps to sample. This number sets the resolution of time/frequency based correlation      |
|                 |    functions by deciding the number of measured times/frequencies to include in the calculation.       |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sc_step        |    Number of time steps between each sampling. This number determines the time/frequency range over    |
|                 |    which correlation functions are measured. The mininum sample time is given by ``timestep`` *        |
|                 |    ``sc_step`` and the maximal sampling time is then determined by ``sc_nstep`` * ``timestep`` *       |
|                 |    ``sc_step``. The minimal/maximal frequencies are then determined by the inverse of the              |
|                 |    maximal/minimal sampling time. Note: with the current sampling condition, ``sc_step`` must be at    |
|                 |    least 2 for :math:`S(\mathbf{q},\omega)` to be sampled. Overridden if both ``sc_emax`` and          |
|                 |    ``sc_eres`` are set. Default: ``1``.                                                                |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sc_sep         |    Number of time steps between the start of subsequent spin correlation measurements.                 |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  qpoints        |    Value: character (F/D/I/B/G/C/X/H/P/A). How the q-points for correlation functions and spin-wave    |
|                 |    calculations are obtained (``F``\ =read from ``qfile`` in Cartesian coordinates (units of           |
|                 |    :math:`2\pi/a`), ``D``\ =read from ``qfile`` in direct coordinates of the reciprocal lattice,       |
|                 |    ``I``/``B``\ =as ``F``/``D`` but with a weight as fourth column, ``G``\ =read from ``qpoints.dat``  |
|                 |    (index and three coordinates per line), ``C``\ =full grid of :math:`N_1\times N_2\times N_3` points |
|                 |    in the Brillouin zone, ``X``\ =as ``C`` but doubled range, ``H``\ =grid from 0 to :math:`(N-1)/N`   |
|                 |    along each reciprocal vector, ``P``\ =plane spanned by the first and third reciprocal lattice       |
|                 |    vectors, ``A``\ =automatic path :math:`\Gamma`-x-y-:math:`\Gamma`-z-y). The generated points are    |
|                 |    written to ``qpoints.out``. Default: ``F``.                                                         |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sc_window_fun  |    Value: integer. Window function applied in the time-to-frequency Fourier transform of the           |
|                 |    correlation functions (1=box, 2=Hann, 3=Hamming, 32=Hamming with exact coefficients,                |
|                 |    4=Blackman-Harris, 5=Nuttall). Applies to all correlation channels (spin, displacement, velocity,   |
|                 |    angular momentum). Default: ``1``.                                                                  |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_ams         |    Spin wave dispersion from the Fourier transform av the exchange interactions, so-called Adiabatic   |
|                 |    Magnon Spectra (AMS) (Y=yes, *N=no*). This version only handles AMS in collinear magnetic           |
|                 |    structures but it is very fast and can therefore be a good option for comparison with the full      |
|                 |    dynamical spectra. If ``do_ams Y`` then one must provide a qfile just as in the case of             |
|                 |    :math:`S(\mathbf{q},\omega)`.                                                                       |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_magdos      |    Value: character (N/Y/A/other). Magnon density of states from the AMS (``Y``\ =calculate from the   |
|                 |    AMS with Gaussian broadening and write ``magdos.<simid>.out``, ``A``\ =read a DOS from              |
|                 |    ``magdosfile`` with columns energy and DOS, ``N``\ =no; any other value, e.g. ``F``, reads          |
|                 |    ``magdosfile`` with columns energy, DOS_x, DOS_y (such as an ``swdos`` file) and uses the           |
|                 |    transverse part). The magnon DOS is used e.g. by the quantum heat bath. Default: ``N``.             |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  magdos_freq    |    Number of frequencies in MDOS calculation from AMS. Around 200 is recommended.                      |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  magdos_sigma   |    Gaussian broadening (in meV) in MDOS calculation from AMS (around 30 is recommended).               |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_autocorr    |    Flag to enable autocorrelation sampling (Y=yes, *N=no*).                                            |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  acfile         |    External file containing waiting times for the autocorrelation measurements.                        |
+-----------------+--------------------------------------------------------------------------------------------------------+

.. %\litem{sc_navrg} Number of spin correlation measurements to average over.

.. \litem{do_sc_local_axis} Modify the sampling for $S(q,\omega)$ so that $S^\bot$ and $S^\parallel$ are sampled instead of $S^x$, $S^y$, $S^z$. This normally improves the simulated spectra for ferromagnets but should be used with care since it can, if misused, suppress low-level excitations. (\emph{Y},N)

.. \litem{sc_local_axis_mix} Determines the rate of updating the local quantization axis used when \rkeyword{do_sc_local_axis}=Y. Values larger than zero can be useful if there are unwanted fluctuations such as global rotations of the whole systems, which can happen for in particular for finite systems such as clusters.


**Spin correlation functions S(q,w)**

.. tabularcolumns:: |l|l|

+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_sr              |    Value: Y/N. Sample the real-space spin correlation function directly (without going through          |
|                     |    reciprocal space), useful for non-periodic systems (``Y``\ =yes, ``N``\ =no). Neighbours within      |
|                     |    ``sc_cr_cut`` are included and the result is written to ``dir_sr.<simid>.out`` and                   |
|                     |    ``dir_sra.<simid>.out`` (radially resolved); sampled every ``sc_sep`` steps. Default: ``N``.         |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  qfile              |    Value: file name. File with the q-points used when ``qpoints`` is ``F``, ``D``, ``I`` or ``B``. The  |
|                     |    first line gives the number of q-points, followed by one line per q-point with three coordinates     |
|                     |    (plus a weight for ``I``/``B``). Default: ``qfile``.                                                 |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  sc_average         |    Value: character (N/E/F). Averaging of :math:`S(\mathbf{q},\omega)` over the whole simulation (``E`` |
|                     |    or ``F``\ =extend the stored time series beyond ``sc_nstep`` samples so that the entire measurement  |
|                     |    phase enters the transform, ``N``\ =only ``sc_nstep`` samples are used). Default: ``N``.             |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_sc_local_axis   |    Value: character (N/Y/B). Resolve the dynamical correlations in a local frame instead of the global  |
|                     |    x, y, z axes (``Y``\ =project each moment on a local frame defined by its (averaged) direction,      |
|                     |    giving transverse and longitudinal components, ``B``\ =sample the component                          |
|                     |    :math:`\mathbf{m}\times\hat{\mathbf{B}}_{eff}` perpendicular to the local effective field,           |
|                     |    ``N``\ =global axes). Improves spectra for ferromagnets but may suppress some excitations. Default:  |
|                     |    ``N``.                                                                                               |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  sc_local_axis_mix  |    Value: real. Mixing parameter for updating the local quantisation axis when ``do_sc_local_axis`` =   |
|                     |    ``Y``: at each sample the axis becomes :math:`(1-x)\,\mathbf{m}_{avg}+x\,\mathbf{m}`. With 0 the     |
|                     |    axis is kept fixed; values > 0 help when the whole system rotates (e.g. finite clusters). Default:   |
|                     |    ``0.0``.                                                                                             |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_sc_dosonly      |    Value: Y/N. Only write the magnon density of states (``swdos.<simid>.out``) and skip writing the     |
|                     |    full :math:`S(\mathbf{q},\omega)` files (``Y``\ =yes, ``N``\ =no). Default: ``N``.                   |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_sc_complex      |    Value: Y/N. Additionally write the complex-valued correlation functions (real and imaginary parts)   |
|                     |    to files prefixed with ``c`` (e.g. ``csqw.<simid>.out``, ``csqt.<simid>.out``) (``Y``\ =yes,         |
|                     |    ``N``\ =no). Default: ``N``.                                                                         |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_sc_tens         |    Value: Y/N. Calculate the full tensorial :math:`S^{\alpha\beta}(\mathbf{q},\omega)` (``Y``\ =yes,    |
|                     |    ``N``\ =no). Writes absolute, real and imaginary parts (``sqwtensa``, ``sqwtensr``, ``sqwtensi``),   |
|                     |    the neutron-scattering intensity with polarisation factor :math:`\delta_{\alpha\beta}-q_\alpha       |
|                     |    q_\beta/q^2` (``sqwintensity``) and its DOS (``swdos_int``); also the static tensor for ``do_sc`` =  |
|                     |    ``C``. Default: ``N``.                                                                               |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_sc_list         |    Value: Y/N. Write, for every q-point and component, the frequency index where                        |
|                     |    :math:`\vert{}S(\mathbf{q},\omega)\vert{}` has its maximum to ``sqw_l.<simid>.out`` (``Y``\ =yes,    |
|                     |    ``N``\ =no); useful for extracting dispersion curves. Default: ``N``.                                |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_sc_connected    |    Value: Y/N. Use the connected correlation function, i.e. subtract the average magnetisation          |
|                     |    :math:`\langle\mathbf{m}\rangle` before sampling (``Y``\ =yes, ``N``\ =no). Default: ``N``.          |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  sc_cr_cut          |    Value: real. Cut-off radius (in units of the lattice constant) for the neighbour list used in the    |
|                     |    direct real-space correlation (``do_sr``). Default: ``1.0``.                                         |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  sc_emax            |    Value: real. Maximum energy (in mRy) of the :math:`S(\mathbf{q},\omega)` spectrum. If both           |
|                     |    ``sc_emax`` and ``sc_eres`` are positive, ``sc_step`` and ``sc_nstep`` are computed from them        |
|                     |    (``sc_nstep`` = ``sc_emax``/``sc_eres``) instead of being taken from input. Default: ``-1.0``.       |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  sc_eres            |    Value: real. Energy resolution (in mRy) of the :math:`S(\mathbf{q},\omega)` spectrum; used together  |
|                     |    with ``sc_emax``. Default: ``-1.0``.                                                                 |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_conv            |    Value: character (N/GQ/GW/GY/LQ/LW/LY/G). Convolution (broadening) of the computed                   |
|                     |    :math:`S(\mathbf{q},\omega)` (``GQ``/``GW``/``GY``\ =Gaussian in q, in :math:`\omega`, or both,      |
|                     |    widths ``sigma_q``/``sigma_w``; ``LQ``/``LW``/``LY``\ =Lorentzian in q, in :math:`\omega`, or both,  |
|                     |    widths ``lorentz_q``/``lorentz_w``; ``G``\ =Gaussian damping applied to :math:`S(\mathbf{q},t)`      |
|                     |    before the time Fourier transform, width ``sigma_w``; ``N``\ =none). Default: ``N``.                 |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  sigma_q            |    Value: real. Width of the Gaussian convolution in q (in units of the q-point index) for ``do_conv``  |
|                     |    = ``GQ`` or ``GY``. Default: ``0.0``.                                                                |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  sigma_w            |    Value: real. Width of the Gaussian convolution in frequency (in units of the frequency index) for    |
|                     |    ``do_conv`` = ``GW`` or ``GY``; also the damping parameter for ``do_conv`` = ``G``. Default:         |
|                     |    ``0.0``.                                                                                             |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  lorentz_q          |    Value: real. Width of the Lorentzian convolution in q (in units of the q-point index) for            |
|                     |    ``do_conv`` = ``LQ`` or ``LY``. Default: ``0.0``.                                                    |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  lorentz_w          |    Value: real. Width of the Lorentzian convolution in frequency (in units of the frequency index) for  |
|                     |    ``do_conv`` = ``LW`` or ``LY``. Default: ``0.0``.                                                    |
+---------------------+---------------------------------------------------------------------------------------------------------+
|  do_bimag           |    Value: Y/N. Intended to sample the bi-magnon correlation function. Note: this keyword is read, but   |
|                     |    currently has no effect in the code. Default: ``N``.                                                 |
+---------------------+---------------------------------------------------------------------------------------------------------+


**Additional correlation channels (uc, vc, lc and cross correlations)**

.. tabularcolumns:: |l|l|

+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc              |    Value: character (N/C/Q/T/Y). Correlation functions of the lattice displacements :math:`\mathbf{u}`   |
|                     |    in spin-lattice dynamics, with the same options as ``do_sc``. Output files use the prefix ``u`` (e.g. |
|                     |    ``uqw.<simid>.out``, ``uwdos.<simid>.out``). Default: ``N``.                                          |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_ur              |    Value: Y/N. Direct real-space sampling of the displacement correlation (as ``do_sr`` for spins).      |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc              |    Value: character (N/C/Q/T/Y). Correlation functions of the atomic velocities :math:`\mathbf{v}` in    |
|                     |    spin-lattice dynamics, with the same options as ``do_sc``. Output files use the prefix ``v``.         |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vr              |    Value: Y/N. Direct real-space sampling of the velocity correlation (as ``do_sr``). Default: ``N``.    |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc              |    Value: character (N/C/Q/T/Y). Correlation functions of the lattice angular momentum                   |
|                     |    :math:`\mathbf{L}` in spin-lattice dynamics, with the same options as ``do_sc``. Output files use the |
|                     |    prefix ``l``. Default: ``N``.                                                                         |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lr              |    Value: Y/N. Direct real-space sampling of the angular-momentum correlation (as ``do_sr``). Default:   |
|                     |    ``N``.                                                                                                |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_suc             |    Value: Y/N. Write the spin-displacement cross correlation (label ``su``):                             |
|                     |    :math:`S(\mathbf{q},\omega)` if both ``do_sc`` and ``do_uc`` are ``Q`` or ``Y``, and                  |
|                     |    :math:`S(\mathbf{q},t)` if both are ``T`` or ``Y`` (``Y``\ =yes, ``N``\ =no). Default: ``N``.         |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uvc             |    Value: Y/N. Write the displacement-velocity cross correlation (label ``uv``), with the same           |
|                     |    conditions on ``do_uc`` and ``do_vc`` as ``do_suc`` (``Y``\ =yes, ``N``\ =no). Default: ``N``.        |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_slc             |    Value: Y/N. Write the spin-angular momentum cross correlation :math:`S(\mathbf{q},t)` (label ``sl``)  |
|                     |    if both ``do_sc`` and ``do_lc`` are ``T`` or ``Y`` (``Y``\ =yes, ``N``\ =no). Default: ``N``.         |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_local_axis   |    Value: character (N/Y/B). Local-frame sampling for the displacement correlation; same as              |
|                     |    ``do_sc_local_axis``. Default: ``N``.                                                                 |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  uc_local_axis_mix  |    Value: real. Mixing parameter for the local axis of the displacement correlation; same as             |
|                     |    ``sc_local_axis_mix``. Default: ``0.0``.                                                              |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_dosonly      |    Value: Y/N. Only write the DOS of the displacement correlation; same as ``do_sc_dosonly``. Default:   |
|                     |    ``N``.                                                                                                |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_complex      |    Value: Y/N. Also write the complex-valued displacement correlation; same as ``do_sc_complex``.        |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_tens         |    Value: Y/N. Write the tensorial displacement correlation; same as ``do_sc_tens``. Default: ``N``.     |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_list         |    Value: Y/N. Write the frequency index of the maxima of the displacement correlation; same as          |
|                     |    ``do_sc_list``. Default: ``N``.                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_proj         |    Value: character (N/C/Q/T/Y). Atom-type projected displacement correlation; same as ``do_sc_proj``.   |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_projch       |    Value: character (N/C/Q/T/Y). Chemical-type projected displacement correlation; same as               |
|                     |    ``do_sc_projch``. Default: ``N``.                                                                     |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_qt_traj      |    Value: Y/N. Counterpart of ``do_qt_traj`` for the displacement correlation. Note: this keyword is     |
|                     |    read, but currently has no effect in the code. Default: ``N``.                                        |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  uc_step            |    Value: integer. Sampling interval (in time steps) for the dynamical displacement correlation; same as |
|                     |    ``sc_step``. Default: ``1``.                                                                          |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  uc_nstep           |    Value: integer. Number of time samples (frequencies) for the displacement correlation; same as        |
|                     |    ``sc_nstep``. Default: ``1``.                                                                         |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  uc_sep             |    Value: integer. Sampling interval for the static displacement correlation; same as ``sc_sep``.        |
|                     |    Default: ``100``.                                                                                     |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  uc_average         |    Value: character (N/E/F). Time averaging of the displacement correlation; same as ``sc_average``.     |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_uc_connected    |    Value: Y/N. Use the connected displacement correlation (subtract the average); same as                |
|                     |    ``do_sc_connected``. Default: ``N``.                                                                  |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  uc_cr_cut          |    Value: real. Real-space cut-off for the direct real-space displacement correlation; same as           |
|                     |    ``sc_cr_cut``. Default: ``1.0``.                                                                      |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_local_axis   |    Value: character (N/Y/B). Local-frame sampling for the velocity correlation; same as                  |
|                     |    ``do_sc_local_axis``. Default: ``N``.                                                                 |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  vc_local_axis_mix  |    Value: real. Mixing parameter for the local axis of the velocity correlation; same as                 |
|                     |    ``sc_local_axis_mix``. Default: ``0.0``.                                                              |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_dosonly      |    Value: Y/N. Only write the DOS of the velocity correlation; same as ``do_sc_dosonly``. Default:       |
|                     |    ``N``.                                                                                                |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_complex      |    Value: Y/N. Also write the complex-valued velocity correlation; same as ``do_sc_complex``. Default:   |
|                     |    ``N``.                                                                                                |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_tens         |    Value: Y/N. Write the tensorial velocity correlation; same as ``do_sc_tens``. Default: ``N``.         |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_list         |    Value: Y/N. Write the frequency index of the maxima of the velocity correlation; same as              |
|                     |    ``do_sc_list``. Default: ``N``.                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_proj         |    Value: character (N/C/Q/T/Y). Atom-type projected velocity correlation; same as ``do_sc_proj``.       |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_projch       |    Value: character (N/C/Q/T/Y). Chemical-type projected velocity correlation; same as ``do_sc_projch``. |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_qt_traj      |    Value: Y/N. Counterpart of ``do_qt_traj`` for the velocity correlation. Note: this keyword is read,   |
|                     |    but currently has no effect in the code. Default: ``N``.                                              |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  vc_step            |    Value: integer. Sampling interval (in time steps) for the dynamical velocity correlation; same as     |
|                     |    ``sc_step``. Default: ``1``.                                                                          |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  vc_nstep           |    Value: integer. Number of time samples (frequencies) for the velocity correlation; same as            |
|                     |    ``sc_nstep``. Default: ``1``.                                                                         |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  vc_sep             |    Value: integer. Sampling interval for the static velocity correlation; same as ``sc_sep``. Default:   |
|                     |    ``100``.                                                                                              |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  vc_average         |    Value: character (N/E/F). Time averaging of the velocity correlation; same as ``sc_average``.         |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_vc_connected    |    Value: Y/N. Use the connected velocity correlation (subtract the average); same as                    |
|                     |    ``do_sc_connected``. Default: ``N``.                                                                  |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  vc_cr_cut          |    Value: real. Real-space cut-off for the direct real-space velocity correlation; same as               |
|                     |    ``sc_cr_cut``. Default: ``1.0``.                                                                      |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_local_axis   |    Value: character (N/Y/B). Local-frame sampling for the angular-momentum correlation; same as          |
|                     |    ``do_sc_local_axis``. Default: ``N``.                                                                 |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  lc_local_axis_mix  |    Value: real. Mixing parameter for the local axis of the angular-momentum correlation; same as         |
|                     |    ``sc_local_axis_mix``. Default: ``0.0``.                                                              |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_dosonly      |    Value: Y/N. Only write the DOS of the angular-momentum correlation; same as ``do_sc_dosonly``.        |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_complex      |    Value: Y/N. Also write the complex-valued angular-momentum correlation; same as ``do_sc_complex``.    |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_tens         |    Value: Y/N. Write the tensorial angular-momentum correlation; same as ``do_sc_tens``. Default: ``N``. |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_list         |    Value: Y/N. Write the frequency index of the maxima of the angular-momentum correlation; same as      |
|                     |    ``do_sc_list``. Default: ``N``.                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_proj         |    Value: character (N/C/Q/T/Y). Atom-type projected angular-momentum correlation; same as               |
|                     |    ``do_sc_proj``. Default: ``N``.                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_projch       |    Value: character (N/C/Q/T/Y). Chemical-type projected angular-momentum correlation; same as           |
|                     |    ``do_sc_projch``. Default: ``N``.                                                                     |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_qt_traj      |    Value: Y/N. Counterpart of ``do_qt_traj`` for the angular-momentum correlation. Note: this keyword is |
|                     |    read, but currently has no effect in the code. Default: ``N``.                                        |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  lc_step            |    Value: integer. Sampling interval (in time steps) for the dynamical angular-momentum correlation;     |
|                     |    same as ``sc_step``. Default: ``1``.                                                                  |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  lc_nstep           |    Value: integer. Number of time samples (frequencies) for the angular-momentum correlation; same as    |
|                     |    ``sc_nstep``. Default: ``1``.                                                                         |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  lc_sep             |    Value: integer. Sampling interval for the static angular-momentum correlation; same as ``sc_sep``.    |
|                     |    Default: ``100``.                                                                                     |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  lc_average         |    Value: character (N/E/F). Time averaging of the angular-momentum correlation; same as ``sc_average``. |
|                     |    Default: ``N``.                                                                                       |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  do_lc_connected    |    Value: Y/N. Use the connected angular-momentum correlation (subtract the average); same as            |
|                     |    ``do_sc_connected``. Default: ``N``.                                                                  |
+---------------------+----------------------------------------------------------------------------------------------------------+
|  lc_cr_cut          |    Value: real. Real-space cut-off for the direct real-space angular-momentum correlation; same as       |
|                     |    ``sc_cr_cut``. Default: ``1.0``.                                                                      |
+---------------------+----------------------------------------------------------------------------------------------------------+


**Adiabatic magnon spectra, magnon DOS and non-collinear LSWT**

.. tabularcolumns:: |l|l|

+--------------------+----------------------------------------------------------------------------------------------------------+
|  magdosfile        |    Value: file name. File with a magnon DOS to read when ``do_magdos`` is ``A`` or another read-in       |
|                    |    option. The first line is a header; then one line per energy (energy in meV followed by the DOS       |
|                    |    column(s)). Default: ``amsdosfile``.                                                                  |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  magdos_lfreq      |    Value: integer. Lower energy limit (in meV) of the AMS magnon DOS; 0 means the minimum magnon energy  |
|                    |    is used. Default: ``0``.                                                                              |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  magdos_hfreq      |    Value: integer. Upper energy limit (in meV) of the AMS magnon DOS; 0 means the maximum magnon energy  |
|                    |    is used. Default: ``0``.                                                                              |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  magdos_rasamples  |    Value: integer. Number of atoms sampled in the random-alloy AMS calculation; 0 means all atoms        |
|                    |    (values larger than the number of atoms are truncated). Default: ``0``.                               |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  do_diamag         |    Value: Y/N. Non-collinear linear spin-wave theory: diagonalise the bosonic spin-wave Hamiltonian      |
|                    |    built from the (tensorial) exchange for the current magnetic configuration (``Y``\ =yes, ``N``\ =no). |
|                    |    Uses the q-points from ``qpoints``/``qfile`` and writes ``ncams.<simid>.out``,                        |
|                    |    ``ncams+q.<simid>.out``, ``ncams-q.<simid>.out`` (modes at :math:`\mathbf{k}`,                        |
|                    |    :math:`\mathbf{k}\pm\mathbf{Q}`), ``ncsqw.<simid>.out`` and ``ncsqw_intensity.<simid>.out``. Default: |
|                    |    ``N``.                                                                                                |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  nc_qvect          |    Value: three reals. Spin-spiral ordering vector :math:`\mathbf{Q}` used in the non-collinear LSWT     |
|                    |    (``do_diamag``), giving the extra modes at :math:`\mathbf{k}\pm\mathbf{Q}`. If non-zero it is also    |
|                    |    used as the fixed spiral vector by the spin-spiral q-minimiser; if zero, the minimiser stores its     |
|                    |    best q here. Default: ``0 0 0``.                                                                      |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  nc_nvect          |    Value: three reals. Rotation axis (normal vector) :math:`\hat{\mathbf{n}}` of the spin spiral, used   |
|                    |    to rotate the correlation tensor in the non-collinear LSWT (``do_diamag``). Default: ``0 0 1``.       |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  nc_eps            |    Value: real. Small diagonal offset added to the spin-wave Hamiltonian in ``do_diamag`` to ensure      |
|                    |    positive definiteness before Cholesky decomposition; values :math:`\le -1` select the built-in value  |
|                    |    :math:`10^{-6}`.                                                                                      |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  do_diamag_full    |    Value: Y/N. Intended to enable the full non-collinear LSWT module (``diamag_full``) for AMS and       |
|                    |    :math:`S(\mathbf{q},\omega)` of general non-collinear magnets. Note: this keyword is read, but        |
|                    |    currently has no effect in the code.                                                                  |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  energy_step       |    Value: integer. Number of energy points for the dynamical correlation function in the ``diamag_full`` |
|                    |    module. Note: this keyword is read, but currently has no effect in the code.                          |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  sigma_corr        |    Value: real. Gaussian broadening (in meV) of the dynamical correlation function in the                |
|                    |    ``diamag_full`` module. Note: this keyword is read, but currently has no effect in the code.          |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  do_correlation    |    Value: Y/N. Calculate the dynamical correlation function :math:`S(\mathbf{q},E)` in the               |
|                    |    ``diamag_full`` module (``Y``\ =yes, ``N``\ =no). Note: this keyword is read, but currently has no    |
|                    |    effect in the code.                                                                                   |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  do_norm_corr      |    Value: Y/N. Normalisation flag for the dynamical correlation function in the ``diamag_full`` module.  |
|                    |    Note: this keyword is read, but currently has no effect in the code.                                  |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  q_vector          |    Value: three reals. Spin-spiral ordering vector (in reciprocal lattice units) for the ``diamag_full`` |
|                    |    module. Note: this keyword is read, but currently has no effect in the code.                          |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  rot_axis          |    Value: three reals. Spiral rotation axis for the ``diamag_full`` module. Note: this keyword is read,  |
|                    |    but currently has no effect in the code.                                                              |
+--------------------+----------------------------------------------------------------------------------------------------------+
|  temp_corr         |    Value: real. Temperature (in K) in the Bose factor of the dynamical correlation function in the       |
|                    |    ``diamag_full`` module. Note: this keyword is read, but currently has no effect in the code.          |
+--------------------+----------------------------------------------------------------------------------------------------------+


**Autocorrelation and Brillouin light scattering**

.. tabularcolumns:: |l|l|

+----------------------+--------------------------------------------------------------------------------------------------------+
|  ac_step             |    Value: integer. Sampling interval (in time steps) for the autocorrelation; samples are also taken   |
|                      |    at the waiting times. Default: ``100``.                                                             |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  ac_buff             |    Value: integer. Number of autocorrelation samples buffered before writing to file. Default: ``10``. |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  do_bls              |    Value: character (N/Y/Q/D). Brillouin light scattering type spectra from an on-the-fly time Fourier |
|                      |    transform of each moment, :math:`\mathbf{m}_i(\omega)` (``Y``\ =site-resolved spectra written to    |
|                      |    ``bls.<simid>.out`` and ``cbls.<simid>.out`` plus the total spectrum ``blsdos.<simid>.out``,        |
|                      |    ``Q``\ =additionally Fourier transformed to the q-points (``blsqres.<simid>.out``), ``N``\ =no).    |
|                      |    Default: ``N``.                                                                                     |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  do_bls_local_axis   |    Value: character (N/Y/B). Sample the BLS spectra in a local frame (``Y``\ =project on a local axis  |
|                      |    following the (mixed) average moment direction, ``B``\ =sample                                      |
|                      |    :math:`\mathbf{m}\times\hat{\mathbf{B}}_{eff}`, ``N``\ =global axes). Default: ``N``.               |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  bls_step            |    Value: integer. Number of time steps between BLS samples; together with ``timestep`` it sets the    |
|                      |    maximum frequency. Default: ``1``.                                                                  |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  bls_nstep           |    Value: integer. Number of BLS samples, i.e. number of frequencies in the BLS spectrum. Default:     |
|                      |    ``1``.                                                                                              |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  bls_nsamples        |    Value: integer. Number of time-shifted BLS sampling series that are averaged (each started          |
|                      |    ``bls_sample_step`` steps after the previous one). Default: ``1``.                                  |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  bls_sample_step     |    Value: integer. Number of time steps between the starts of consecutive BLS sampling series (see     |
|                      |    ``bls_nsamples``). Default: ``1``.                                                                  |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  bls_window          |    Value: integer. Number of measurement windows for the BLS power spectra; if larger than 1, a time   |
|                      |    column is added to the BLS output files. Default: ``1``.                                            |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  bls_local_axis_mix  |    Value: real. Mixing parameter for updating the local axis when ``do_bls_local_axis`` = ``Y`` (cf.   |
|                      |    ``sc_local_axis_mix``). Default: ``0.0``.                                                           |
+----------------------+--------------------------------------------------------------------------------------------------------+
|  bls_window_fun      |    Value: integer. Window function for the BLS time Fourier transform (1=box, 2=Hann, 3=Hamming,       |
|                      |    4=Blackman-Harris). Default: ``1``.                                                                 |
+----------------------+--------------------------------------------------------------------------------------------------------+




Temperature and random numbers
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+---------------------------------------------------------------------------------------------------------+
|  temperature  |    Value: file name. Temperature file used when ``gradient`` is ``Y`` or ``F``. For ``gradient F`` it   |
|               |    holds one line per atom with the atom index and its temperature (K); for ``gradient Y`` it holds the |
|               |    boundary specification keywords ``tbound_x``, ``tbound_y``, ``tbound_z``. Default: ``tempfile``.     |
+---------------+---------------------------------------------------------------------------------------------------------+
|  gradient     |    Value: Y/N/F. Spatially varying temperature (``N``\ =homogeneous temperature ``temp``,               |
|               |    ``Y``\ =temperature profile computed from boundary temperatures given in the ``temperature`` file,   |
|               |    ``F``\ =site-resolved temperatures read from the ``temperature`` file). Default: ``N``.              |
+---------------+---------------------------------------------------------------------------------------------------------+
|  do_qhb       |    Value: character. Quantum heat bath: rescale the simulation temperature using a magnon density of    |
|               |    states so that the thermal populations mimic quantum (Bose-Einstein) statistics (``N``\ =off,        |
|               |    ``Q``\ =quantum statistics with m-DOS scaled by the magnetization, ``R``\ =as ``Q`` but renormalized |
|               |    to classical statistics at the maximum magnon energy, ``P``\ =renormalized with a cutoff at          |
|               |    :math:`k_B T_c`, ``T``\ =direct integration of the m-DOS without rescaling). Requires a magnon DOS   |
|               |    (see ``do_magdos``). Default: ``N``.                                                                 |
+---------------+---------------------------------------------------------------------------------------------------------+
|  qhb_mode     |    Value: character (2). How the critical temperature/magnetization scaling for ``do_qhb`` is obtained  |
|               |    (``TC``\ =use ``tcurie``, ``TM``\ =mean-field :math:`T_c` from the AMS calculation, ``TR``\ =RPA     |
|               |    :math:`T_c` from the AMS calculation, ``MT``\ =scale with the measured magnetization :math:`m/m_s`). |
|               |    Default: ``TC``.                                                                                     |
+---------------+---------------------------------------------------------------------------------------------------------+
|  tcurie       |    Value: real. Curie temperature (K) used by the quantum heat bath when ``qhb_mode TC``. Default:      |
|               |    ``0.01``.                                                                                            |
+---------------+---------------------------------------------------------------------------------------------------------+
|  ziggurat     |    Value: Y/N. If ``Y``, Gaussian random numbers for the thermal field are generated with the ziggurat  |
|               |    method. Default: ``Y``.                                                                              |
+---------------+---------------------------------------------------------------------------------------------------------+
|  rngpol       |    Value: Y/N. If ``Y``, draw the three components of random vectors in spherical coordinates instead   |
|               |    of independently. Note: this keyword is read, but currently has no effect in the code. Default:      |
|               |    ``N``.                                                                                               |
+---------------+---------------------------------------------------------------------------------------------------------+
|  para_rng     |    Value: T/F. If ``T``, generate the thermal random numbers in parallel over OpenMP threads, each      |
|               |    thread seeded with ``tseed`` plus its thread number. Results then depend on the number of threads.   |
|               |    Default: ``F``.                                                                                      |
+---------------+---------------------------------------------------------------------------------------------------------+
|  use_vsl      |    Value: T/F. Use the Intel MKL Vector Statistics Library (VSL) random number generators. Only         |
|               |    effective if the code was compiled with VSL support. Default: ``T if compiled with VSL, otherwise    |
|               |    F``.                                                                                                 |
+---------------+---------------------------------------------------------------------------------------------------------+


Three-temperature model
^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+------------------+--------------------------------------------------------------------------------------------------------+
|  do_3tm          |    Value: Y/N/E. Three-temperature model for spin-lattice dynamics (``mode R``) (``N``\ =off,          |
|                  |    ``Y``\ =electron, lattice and spin temperatures evolved by the 3TM with a laser pulse; spins are    |
|                  |    thermalized at the spin temperature and the lattice at the lattice temperature,                     |
|                  |    ``E``\ =electron-only: spin and lattice temperatures are measured from the dynamics and only the    |
|                  |    electron temperature is evolved, which then acts as the bath for spins and lattice). Default:       |
|                  |    ``N``.                                                                                              |
+------------------+--------------------------------------------------------------------------------------------------------+
|  gamma_ce        |    Value: real. Electronic heat-capacity prefactor :math:`\gamma` (J/m\ :sup:`3`/K\ :sup:`2`), with    |
|                  |    :math:`C_e=\gamma T_e`, for ``do_3tm``.                                                             |
+------------------+--------------------------------------------------------------------------------------------------------+
|  ce              |    Value: real. Constant electronic heat capacity (J/m\ :sup:`3`/K) for the 3TM. Note: this keyword is |
|                  |    read, but currently has no effect in the code. Default: ``6.0e3``.                                  |
+------------------+--------------------------------------------------------------------------------------------------------+
|  cl              |    Value: real. Lattice heat capacity (J/m\ :sup:`3`/K) for the 3TM (used unless a                     |
|                  |    temperature-dependent table is read). Default: ``2.2e6``.                                           |
+------------------+--------------------------------------------------------------------------------------------------------+
|  cs              |    Value: real. Spin heat capacity (J/m\ :sup:`3`/K) for the 3TM (used unless a temperature-dependent  |
|                  |    table is read). Default: ``0.7e6``.                                                                 |
+------------------+--------------------------------------------------------------------------------------------------------+
|  gel             |    Value: real. Electron-lattice coupling constant (W/m\ :sup:`3`/K) in the 3TM. Default: ``8.0e17``.  |
+------------------+--------------------------------------------------------------------------------------------------------+
|  gsl             |    Value: real. Spin-lattice coupling constant (W/m\ :sup:`3`/K) in the 3TM. Default: ``0.3e17``.      |
+------------------+--------------------------------------------------------------------------------------------------------+
|  ges             |    Value: real. Electron-spin coupling constant (W/m\ :sup:`3`/K) in the 3TM. Default: ``6.0e17``.     |
+------------------+--------------------------------------------------------------------------------------------------------+
|  p_pulse         |    Value: real. Fluence of the Gaussian laser pulse heating the electron system (J/m\ :sup:`2`) in the |
|                  |    3TM. Default: ``1700.0``.                                                                           |
+------------------+--------------------------------------------------------------------------------------------------------+
|  t0_pulse        |    Value: real. Time (s) of the centre of the Gaussian laser pulse in the 3TM. Default: ``1.0e-12``.   |
+------------------+--------------------------------------------------------------------------------------------------------+
|  sigma_pulse     |    Value: real. Width (standard deviation, s) of the Gaussian laser pulse in the 3TM. Default:         |
|                  |    ``0.02e-12``.                                                                                       |
+------------------+--------------------------------------------------------------------------------------------------------+
|  temp_spin_init  |    Value: real. Initial spin temperature (K) for the 3TM. A negative value means ``temp`` is used.     |
|                  |    Default: ``-1.0``.                                                                                  |
+------------------+--------------------------------------------------------------------------------------------------------+
|  temp_latt_init  |    Value: real. Initial lattice temperature (K) for the 3TM. A negative value means ``temp`` is used.  |
|                  |    Default: ``-1.0``.                                                                                  |
+------------------+--------------------------------------------------------------------------------------------------------+
|  temp_elec_init  |    Value: real. Initial electron temperature (K) for the 3TM. A negative value means ``temp`` is used. |
|                  |    Default: ``-1.0``.                                                                                  |
+------------------+--------------------------------------------------------------------------------------------------------+
|  temp_final      |    Value: real. Ambient temperature (K) towards which the electron system is cooled with rate          |
|                  |    ``g_cool`` in the 3TM. Default: ``300.0``.                                                          |
+------------------+--------------------------------------------------------------------------------------------------------+
|  g_cool          |    Value: real. Coupling of the electron system to the environment (heat sink at ``temp_final``) in    |
|                  |    the 3TM, in the same units as the coupling constants (W/m\ :sup:`3`/K). Default: ``5.0e10``.        |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_ct_temp      |    Value: Y/N. Use temperature-dependent heat capacities for all three subsystems, read from the file  |
|                  |    given by ``cv_file``. Default: ``N``.                                                               |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_cs_temp      |    Value: Y/N. Use a temperature-dependent spin heat capacity read from ``cv_spinfile`` instead of the |
|                  |    constant ``cs``. Default: ``N``.                                                                    |
+------------------+--------------------------------------------------------------------------------------------------------+
|  do_cl_temp      |    Value: Y/N. Use a temperature-dependent lattice heat capacity read from ``cv_lattfile`` instead of  |
|                  |    the constant ``cl``. Default: ``N``.                                                                |
+------------------+--------------------------------------------------------------------------------------------------------+
|  cv_file         |    Value: file name. File with temperature-dependent heat capacities for the 3TM; sets ``do_ct_temp    |
|                  |    Y``. Each line contains temperature (K) followed by the lattice, spin and electron heat capacities  |
|                  |    (in units of :math:`k_B` per atom).                                                                 |
+------------------+--------------------------------------------------------------------------------------------------------+
|  cv_spinfile     |    Value: file name. File with the temperature-dependent spin heat capacity (two columns: temperature  |
|                  |    (K) and :math:`C_s` in units of :math:`k_B` per atom), used when ``do_cs_temp Y``.                  |
+------------------+--------------------------------------------------------------------------------------------------------+
|  cv_lattfile     |    Value: file name. File with the temperature-dependent lattice heat capacity (two columns:           |
|                  |    temperature (K) and :math:`C_l` in units of :math:`k_B` per atom), used when ``do_cl_temp Y``.      |
+------------------+--------------------------------------------------------------------------------------------------------+
|  print_3tm_step  |    Value: integer. Interval (in time steps) between writes of the spin, lattice and electron           |
|                  |    temperatures to ``temperature_3tm.simid.out`` in the electron-only 3TM (``do_3tm E``). Default:     |
|                  |    ``100``.                                                                                            |
+------------------+--------------------------------------------------------------------------------------------------------+


External and time-dependent fields
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+-----------------+--------------------------------------------------------------------------------------------------------+
|  locfield       |    Value: file name. File with a local (site-dependent) static magnetic field for each atom in the     |
|                 |    unit cell, added to ``hfield``. The file has NA lines with atom index and the three field           |
|                 |    components (T). Using this keyword sets ``do_bpulse 5``.                                            |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  siteatomfield  |    Value: file name. File with a site-dependent static magnetic field for every atom in the whole      |
|                 |    system (used with ``do_bpulse 6``). Each line holds the atom index and the three field components   |
|                 |    (T); normally Natom lines.                                                                          |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  bpulsefile     |    Value: file name. File describing the field pulse for ``do_bpulse`` 1-4: a header line, the field   |
|                 |    amplitude vector :math:`B_0` (three reals, T), a time step, the number of steps between field       |
|                 |    updates, the number of shape parameters N, and then N lines with one shape parameter each (e.g.     |
|                 |    start/centre time, end time or width, and amplitude factor). Default: ``bpulsefile``.               |
+-----------------+--------------------------------------------------------------------------------------------------------+


Microwave fields and moving field sources
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf                            |    Value: character (N/Y/P/I/S/W). Adds a monochromatic microwave (AC) field :math:`\mathbf{B}(t)=B_0\hat{\mathbf{n}}\sin(2\pi f t)` to the external field (``Y``\ =global field for the    |
|                                 |    whole run, ``P``\ =global field only during the first ``mwf_pulse_time`` steps, ``I``\ =global pulse with :math:`\sin^2(2\pi f t)` time dependence during the first ``mwf_pulse_time``   |
|                                 |    steps, ``S``\ =site-dependent field read from ``mwf_site_file``, ``W``\ =site-dependent field only during the first ``mwf_pulse_time`` steps, ``N``\ =off). Amplitude, direction and     |
|                                 |    frequency are set with ``mwfampl``, ``mwfdir`` and ``mwffreq``. Default: ``N``.                                                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwfdir                         |    Value: three reals. Direction vector :math:`\hat{\mathbf{n}}` of the global monochromatic microwave field (used for ``mwf`` = ``Y``, ``P``, ``I``). The vector is not normalised by the  |
|                                 |    code, so its length scales the amplitude. Default: ``0 0 0``.                                                                                                                            |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwfampl                        |    Value: real. Amplitude :math:`B_0` (in Tesla) of the monochromatic microwave field. Default: ``0.0``.                                                                                    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwffreq                        |    Value: real. Frequency :math:`f` (in Hz) of the monochromatic microwave field; the field oscillates as :math:`\sin(2\pi f t)` with :math:`t` the simulation time in seconds. Default:    |
|                                 |    ``0.0``.                                                                                                                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_pulse_time                 |    Value: integer. Number of time steps during which the monochromatic microwave field is on for the pulsed modes (``mwf`` = ``P``, ``I`` or ``W``); after that the field is set to zero.   |
|                                 |    Default: ``0``.                                                                                                                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_site_file                  |    Value: file name. File with the site-dependent monochromatic microwave field used when ``mwf`` = ``S`` or ``W``. Each line contains ``isite Bx By Bz``, where the vector is multiplied   |
|                                 |    by ``mwfampl``; normally one line per atom (a warning is printed if the number of lines differs from the number of atoms). Default: ``mwf_site_file``.                                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  site_phase                     |    Value: Y/N. Adds a site-dependent phase :math:`\phi_i` to the site-resolved monochromatic microwave field, :math:`\sin(2\pi f t+\phi_i)`, with phases read from ``site_phase_file``      |
|                                 |    (``Y``\ =yes, ``N``\ =no). Only used when ``mwf`` = ``S`` or ``W``. Default: ``N``.                                                                                                      |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  site_phase_file                |    Value: file name. File with the site-dependent phases (``site_phase`` = ``Y``). Each line contains ``isite phase``, with the phase in radians. Default: ``phase_site_file``.             |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mwf                        |    Value: Y/N. Write the monochromatic microwave field to ``mwf.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mwf_step`` steps and buffered ``mwf_buff`` samples at a time.      |
|                                 |    Default: ``N``.                                                                                                                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_step                       |    Value: integer. Sampling interval (in time steps) for printing the monochromatic microwave field (``prn_mwf``). Default: ``1000``.                                                       |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_buff                       |    Value: integer. Number of samples buffered before the monochromatic microwave field is written to file (``prn_mwf``). Default: ``100``.                                                  |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss                      |    Value: character (N/Y/P/S/W). Adds a frequency-broadened (Gaussian time envelope) microwave field :math:`\mathbf{B}(t)=B_0\hat{\mathbf{n}}\sin(2\pi f t)\,e^{-t^2/2(\sigma_t T)^2}`,     |
|                                 |    where :math:`T` is the total simulation time (``Y``\ =global field, ``P``\ =global field during the first ``mwf_gauss_pulse_time`` steps, ``S``\ =site-dependent field from              |
|                                 |    ``mwf_gauss_site_file``, ``W``\ =site-dependent and pulsed, ``N``\ =off). Parameters are given by the other ``mwf_gauss_*`` keywords. Default: ``N``.                                    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_dir                  |    Value: three reals. Direction vector of the global frequency-broadened microwave field (``mwf_gauss`` = ``Y`` or ``P``); not normalised by the code. Default: ``0 0 0``.                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_ampl                 |    Value: real. Amplitude (in Tesla) of the frequency-broadened microwave field. Default: ``0.0``.                                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_freq                 |    Value: real. Carrier frequency (in Hz) of the frequency-broadened microwave field. Default: ``0.0``.                                                                                     |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_time_sigma           |    Value: real. Width :math:`\sigma_t` of the Gaussian time envelope of the frequency-broadened microwave field, given as a fraction of the total simulation time (the envelope is          |
|                                 |    :math:`e^{-t^2/2(\sigma_t T)^2}`, centred at :math:`t=0`). Default: ``0.0``.                                                                                                             |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_pulse_time           |    Value: integer. Number of time steps during which the frequency-broadened microwave field is on for the pulsed modes (``mwf_gauss`` = ``P`` or ``W``). Default: ``0``.                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_site_file            |    Value: file name. File with the site-dependent frequency-broadened microwave field (``mwf_gauss`` = ``S`` or ``W``). Each line contains ``isite Bx By Bz``, the vector being multiplied  |
|                                 |    by ``mwf_gauss_ampl``. Default: ``mwf_gauss_site_file``.                                                                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mwf_gauss                  |    Value: Y/N. Write the frequency-broadened microwave field to ``mwf_gauss.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mwf_gauss_step`` steps. Default: ``N``.                |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_step                 |    Value: integer. Sampling interval (in time steps) for printing the frequency-broadened microwave field (``prn_mwf_gauss``). Default: ``1000``.                                           |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_buff                 |    Value: integer. Number of samples buffered before the frequency-broadened microwave field is written to file (``prn_mwf_gauss``). Default: ``100``.                                      |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial              |    Value: character (N/Y/P). Adds a frequency-broadened microwave field that is also Gaussian-shaped in space around one or more centre atoms,                                              |
|                                 |    :math:`\mathbf{B}_i(t)=B_0\hat{\mathbf{n}}_c\sin(2\pi f t)e^{-t^2/2(\sigma_t T)^2}e^{-\sum_\alpha(r_{i\alpha}-R_{c\alpha})^2/2\sigma_\alpha^2}` (``Y``\ =on, ``P``\ =on during the first |
|                                 |    ``mwf_gauss_spatial_pulse_time`` steps, ``N``\ =off). Centres and directions are read from ``mwf_gauss_spatial_site_file``. Default: ``N``.                                              |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_ampl         |    Value: real. Amplitude (in Tesla) of the spatially Gaussian, frequency-broadened microwave field. Default: ``0.0``.                                                                      |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_freq         |    Value: real. Carrier frequency (in Hz) of the spatially Gaussian, frequency-broadened microwave field. Default: ``0.0``.                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_pulse_time   |    Value: integer. Number of time steps during which the spatially Gaussian microwave field is on when ``mwf_gauss_spatial`` = ``P``. Default: ``0``.                                       |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_time_sigma   |    Value: real. Width of the Gaussian time envelope of the spatially Gaussian microwave field, as a fraction of the total simulation time (see ``mwf_gauss_time_sigma``). Default: ``0.0``. |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_space_sigma  |    Value: three reals. Spatial widths :math:`\sigma_x, \sigma_y, \sigma_z` of the Gaussian profile of the spatially Gaussian microwave field (in units of the atomic coordinates, i.e.      |
|                                 |    lattice constants). Default: ``0 0 0``.                                                                                                                                                  |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_site_file    |    Value: file name. File with the centres of the spatially Gaussian microwave field. Each line contains ``iatom nx ny nz``: the atom number at the centre of a Gaussian and the field      |
|                                 |    direction for that centre; several lines give several superposed Gaussians. Default: ``mwf_gauss_spatial_site_file``.                                                                    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mwf_gauss_spatial          |    Value: Y/N. Write the spatially Gaussian microwave field to ``mwf_gauss_s.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mwf_gauss_spatial_step`` steps. Default: ``N``.       |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_step         |    Value: integer. Sampling interval (in time steps) for printing the spatially Gaussian microwave field. Default: ``1000``.                                                                |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_gauss_spatial_buff         |    Value: integer. Number of samples buffered before the spatially Gaussian microwave field is written to file. Default: ``100``.                                                           |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss                      |    Value: character (N/Y/P). Adds a static (time-independent) Gaussian-shaped field whose centre moves along a trajectory of atoms read from ``mov_gauss_file`` (``Y``\ =on, ``P``\ =on     |
|                                 |    during the first ``mov_gauss_pulse_time`` steps, ``N``\ =off). The centre advances to the next atom in the file every ``mov_gauss_step`` steps. Default: ``N``.                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss_step                 |    Value: integer. Number of time steps between moves of the centre of the moving Gaussian field to the next trajectory point in ``mov_gauss_file``. Default: ``0``.                        |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss_ampl                 |    Value: real. Amplitude (in Tesla) of the moving Gaussian-shaped static field. Default: ``0.0``.                                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss_pulse_time           |    Value: integer. Number of time steps during which the moving Gaussian field is on when ``mov_gauss`` = ``P``. Default: ``0``.                                                            |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss_space_sigma          |    Value: three reals. Spatial widths :math:`\sigma_x, \sigma_y, \sigma_z` of the moving Gaussian-shaped static field (see ``mwf_gauss_spatial_space_sigma``). Default: ``0 0 0``.          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss_file                 |    Value: file name. Trajectory file for the moving Gaussian-shaped static field. Each line contains ``iatom nx ny nz``: the atom at which the field is centred and the field direction;    |
|                                 |    lines are visited in order. Default: ``mov_gauss_file``.                                                                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mov_gauss                  |    Value: Y/N. Write the moving Gaussian-shaped static field to ``mov_gauss.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mov_gauss_pstep`` steps. Default: ``N``.               |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss_pstep                |    Value: integer. Sampling interval (in time steps) for printing the moving Gaussian-shaped static field. Default: ``1000``.                                                               |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_gauss_buff                 |    Value: integer. Number of samples buffered before the moving Gaussian-shaped static field is written to file. Default: ``100``.                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle                     |    Value: character (N/Y/P). Adds a static field of constant magnitude inside a sphere of radius ``mov_circle_radius`` whose centre moves along a trajectory of atoms read from             |
|                                 |    ``mov_circle_file`` (``Y``\ =on, ``P``\ =on during the first ``mov_circle_pulse_time`` steps, ``N``\ =off). The field is zero outside the sphere. Default: ``N``.                        |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle_step                |    Value: integer. Number of time steps between moves of the centre of the moving circular field to the next trajectory point (cf. ``mov_gauss_step``). Default: ``0``.                     |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle_ampl                |    Value: real. Amplitude (in Tesla) of the moving circular static field. Default: ``0.0``.                                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle_pulse_time          |    Value: integer. Number of time steps during which the moving circular field is on when ``mov_circle`` = ``P``. Default: ``0``.                                                           |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle_radius              |    Value: real. Radius (in units of the atomic coordinates, i.e. lattice constants) of the region where the moving circular field acts. Default: ``0.0``.                                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle_file                |    Value: file name. Trajectory file for the moving circular static field, same format as ``mov_gauss_file`` (``iatom nx ny nz`` per line). Default: ``mov_circle_file``.                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mov_circle                 |    Value: Y/N. Write the moving circular static field to ``mov_circle.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mov_circle_pstep`` steps. Default: ``N``.                    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle_pstep               |    Value: integer. Sampling interval (in time steps) for printing the moving circular static field. Default: ``1000``.                                                                      |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_circle_buff                |    Value: integer. Number of samples buffered before the moving circular static field is written to file. Default: ``100``.                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square                     |    Value: character (N/Y/P). Adds a static field of constant magnitude inside a box around a centre that moves along a trajectory of atoms read from ``mov_square_file`` (``Y``\ =on,       |
|                                 |    ``P``\ =on during the first ``mov_square_pulse_time`` steps, ``N``\ =off). The box size is set by ``mov_square_dimensions``. Default: ``N``.                                             |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square_step                |    Value: integer. Number of time steps between moves of the centre of the moving box-shaped field to the next trajectory point (cf. ``mov_gauss_step``). Default: ``0``.                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square_ampl                |    Value: real. Amplitude (in Tesla) of the moving box-shaped static field. Default: ``0.0``.                                                                                               |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square_pulse_time          |    Value: integer. Number of time steps during which the moving box-shaped field is on when ``mov_square`` = ``P``. Default: ``0``.                                                         |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square_dimensions          |    Value: three reals. Half-widths of the box (in units of the atomic coordinates) in x, y and z: the field acts on atoms with :math:`\vert{}r_\alpha-R_\alpha\vert{}\le d_\alpha` for all  |
|                                 |    three directions. Default: ``0 0 0``.                                                                                                                                                    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square_file                |    Value: file name. Trajectory file for the moving box-shaped static field, same format as ``mov_gauss_file``. Default: ``mov_square_file``.                                               |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mov_square                 |    Value: Y/N. Write the moving box-shaped static field to ``mov_square.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mov_square_pstep`` steps.                                  |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square_pstep               |    Value: integer. Sampling interval (in time steps) for printing the moving box-shaped static field.                                                                                       |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mov_square_buff                |    Value: integer. Number of samples buffered before the moving box-shaped static field is written to file.                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss                  |    Value: character (N/Y/P). Moving Gaussian-shaped microwave field: like ``mov_gauss``, but the field oscillates as :math:`\sin(2\pi f t)` with a Gaussian time envelope                   |
|                                 |    (``mwf_mov_gauss_time_sigma``) (``Y``\ =on, ``P``\ =on during the first ``mwf_mov_gauss_pulse_time`` steps, ``N``\ =off). The trajectory is read from the file given by                  |
|                                 |    ``mwf_mov_gauss_file``. Default: ``N``.                                                                                                                                                  |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_step             |    Value: integer. Number of time steps between moves of the centre of the moving Gaussian microwave field (cf. ``mov_gauss_step``). Default: ``0``.                                        |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_ampl             |    Value: real. Amplitude (in Tesla) of the moving Gaussian-shaped microwave field. Default: ``0.0``.                                                                                       |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_freq             |    Value: real. Frequency (in Hz) of the moving Gaussian-shaped microwave field. Default: ``0.0``.                                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_pulse_time       |    Value: integer. Number of time steps during which the moving Gaussian microwave field is on when ``mwf_mov_gauss`` = ``P``. Default: ``0``.                                              |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_space_sigma      |    Value: three reals. Spatial widths of the moving Gaussian-shaped microwave field (see ``mwf_gauss_spatial_space_sigma``). Default: ``0 0 0``.                                            |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_time_sigma       |    Value: real. Width of the Gaussian time envelope of the moving Gaussian microwave field, as a fraction of the total simulation time (see ``mwf_gauss_time_sigma``). Default: ``0.0``.    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_file             |    Value: file name. Trajectory file for the moving Gaussian-shaped microwave field, same format as ``mov_gauss_file``. Default: ``mwf_mov_gauss_file``.                                    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mwf_mov_gauss              |    Value: Y/N. Write the moving Gaussian microwave field to ``mwf_mov_gauss.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mwf_mov_gauss_pstep`` steps. Default: ``N``.           |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_pstep            |    Value: integer. Sampling interval (in time steps) for printing the moving Gaussian microwave field. Default: ``1000``.                                                                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_gauss_buff             |    Value: integer. Number of samples buffered before the moving Gaussian microwave field is written to file. Default: ``100``.                                                              |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle                 |    Value: character (N/Y/P). Moving circular microwave field: like ``mov_circle`` (constant magnitude within a sphere of radius ``mwf_mov_circle_radius``), but oscillating as              |
|                                 |    :math:`\sin(2\pi f t)` with a Gaussian time envelope (``Y``\ =on, ``P``\ =pulsed, ``N``\ =off). Default: ``N``.                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_step            |    Value: integer. Number of time steps between moves of the centre of the moving circular microwave field. Default: ``0``.                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_ampl            |    Value: real. Amplitude (in Tesla) of the moving circular microwave field. Default: ``0.0``.                                                                                              |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_freq            |    Value: real. Frequency (in Hz) of the moving circular microwave field. Default: ``0.0``.                                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_pulse_time      |    Value: integer. Number of time steps during which the moving circular microwave field is on when ``mwf_mov_circle`` = ``P``. Default: ``0``.                                             |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_radius          |    Value: real. Radius (in units of the atomic coordinates) of the moving circular microwave field. Default: ``0.0``.                                                                       |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_time_sigma      |    Value: real. Width of the Gaussian time envelope of the moving circular microwave field, as a fraction of the total simulation time. Default: ``0.0``.                                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_file            |    Value: file name. Trajectory file for the moving circular microwave field, same format as ``mov_gauss_file``. Default: ``mwf_mov_circle_file``.                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mwf_mov_circle             |    Value: Y/N. Write the moving circular microwave field to ``mwf_mov_circle.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mwf_mov_circle_pstep`` steps. Default: ``N``.         |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_pstep           |    Value: integer. Sampling interval (in time steps) for printing the moving circular microwave field. Default: ``1000``.                                                                   |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_circle_buff            |    Value: integer. Number of samples buffered before the moving circular microwave field is written to file. Default: ``100``.                                                              |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square                 |    Value: character (N/Y/P). Moving box-shaped microwave field: like ``mov_square`` (constant magnitude within a box of half-widths ``mwf_mov_square_dimensions``), but oscillating as      |
|                                 |    :math:`\sin(2\pi f t)` with a Gaussian time envelope (``Y``\ =on, ``P``\ =pulsed, ``N``\ =off). Default: ``N``.                                                                          |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_step            |    Value: integer. Number of time steps between moves of the centre of the moving box-shaped microwave field. Default: ``0``.                                                               |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_ampl            |    Value: real. Amplitude (in Tesla) of the moving box-shaped microwave field. Default: ``0.0``.                                                                                            |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_freq            |    Value: real. Frequency (in Hz) of the moving box-shaped microwave field. Default: ``0.0``.                                                                                               |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_pulse_time      |    Value: integer. Number of time steps during which the moving box-shaped microwave field is on when ``mwf_mov_square`` = ``P``. Default: ``0``.                                           |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_dimensions      |    Value: three reals. Half-widths in x, y and z (in units of the atomic coordinates) of the box of the moving microwave field. Default: ``0 0 0``.                                         |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_time_sigma      |    Value: real. Width of the Gaussian time envelope of the moving box-shaped microwave field, as a fraction of the total simulation time. Default: ``0.0``.                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_file            |    Value: file name. Trajectory file for the moving box-shaped microwave field, same format as ``mov_gauss_file``. Default: ``mwf_mov_square_file``.                                        |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_mwf_mov_square             |    Value: Y/N. Write the moving box-shaped microwave field to ``mwf_mov_square.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``mwf_mov_square_pstep`` steps.                       |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_pstep           |    Value: integer. Sampling interval (in time steps) for printing the moving box-shaped microwave field.                                                                                    |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  mwf_mov_square_buff            |    Value: integer. Number of samples buffered before the moving box-shaped microwave field is written to file.                                                                              |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  do_gauss                       |    Value: character (N/Y/P). Adds a static Gaussian-shaped field :math:`\mathbf{B}_i=B_0\hat{\mathbf{n}}_c e^{-\sum_\alpha(r_{i\alpha}-R_{c\alpha})^2/2\sigma_\alpha^2}` around one or more |
|                                 |    centre atoms listed in ``gauss_site_file`` (``Y``\ =on, ``P``\ =on during the first ``gauss_pulse_time`` steps, ``N``\ =off). Default: ``N``.                                            |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  gauss_spatial_ampl             |    Value: real. Amplitude (in Tesla) of the static Gaussian-shaped field. Default: ``0.0``.                                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  gauss_spatial_sigma            |    Value: three reals. Spatial widths :math:`\sigma_x, \sigma_y, \sigma_z` of the static Gaussian-shaped field (see ``mwf_gauss_spatial_space_sigma``). Default: ``0 0 0``.                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  gauss_pulse_time               |    Value: integer. Number of time steps during which the static Gaussian field is on when ``do_gauss`` = ``P``. Default: ``0``.                                                             |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  gauss_site_file                |    Value: file name. File with the centres of the static Gaussian-shaped field: each line contains ``iatom nx ny nz`` (centre atom and field direction); several lines give superposed      |
|                                 |    Gaussians. Default: ``gauss_site_file``.                                                                                                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  prn_gauss                      |    Value: Y/N. Write the static Gaussian-shaped field to ``gauss.<simid>.out`` (``Y``\ =yes, ``N``\ =no), sampled every ``gauss_step`` steps. Default: ``N``.                               |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  gauss_step                     |    Value: integer. Sampling interval (in time steps) for printing the static Gaussian-shaped field. Default: ``1000``.                                                                      |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
|  gauss_buff                     |    Value: integer. Number of samples buffered before the static Gaussian-shaped field is written to file. Default: ``100``.                                                                 |
+---------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+


Spin-transfer and spin-orbit torques
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+-----------------+--------------------------------------------------------------------------------------------------------+
|  stt            |    Value: character. Spin-transfer torque (``N``\ =off, ``A``\ =adiabatic and non-adiabatic Zhang-Li   |
|                 |    torque from the spatial magnetization gradient along the current ``jvec``, ``F``\ =torque           |
|                 |    :math:`\mathbf{m}\times\mathbf{j}` from a current polarized along a fixed direction given by        |
|                 |    ``jvec``). Default: ``N``.                                                                          |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  jvec           |    Value: three reals. Spin-current vector used for the spin-transfer torque (``stt``) and the spin    |
|                 |    Hall torque (``do_she``) when no site-resolved file is used. It is given in internal units; the     |
|                 |    corresponding current density (A/m\ :sup:`2`) is printed at start-up.                               |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  jsite          |    Value: Y/N. If ``Y``, read a site-dependent current vector from ``jvecfile`` instead of the uniform |
|                 |    ``jvec``. Default: ``N``.                                                                           |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  jvecfile       |    Value: file name. File with the site-dependent current vectors (``jsite Y``): one line per atom in  |
|                 |    the system with atom index and three current components. Default: ``jvecfile``.                     |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  adibeta        |    Value: real. Non-adiabaticity parameter :math:`\beta` of the Zhang-Li spin-transfer torque (``stt   |
|                 |    A``). Default: ``0.0``.                                                                             |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_she         |    Value: Y/N. Include the spin Hall effect torque generated by a charge current ``jvec`` in an        |
|                 |    adjacent heavy-metal layer; its strength is set by ``she_angle``, ``spin_pol`` and ``thick_ferro``. |
|                 |    Default: ``N``.                                                                                     |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  spin_pol       |    Value: real. Spin polarization of the current, used for the current-density conversion and the spin |
|                 |    Hall torque prefactor. Default: ``0.0``.                                                            |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  she_angle      |    Value: real. Spin Hall angle used in the spin Hall torque (``do_she Y``). Default: ``0.0``.         |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  thick_ferro    |    Value: real. Thickness of the ferromagnetic layer in units of the lattice constant, used in the     |
|                 |    spin Hall torque (``do_she Y``). Default: ``0.0``.                                                  |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  do_sot         |    Value: Y/N. Include a general spin-orbit torque with a field-like term                              |
|                 |    :math:`\tau_{FL}\mathbf{m}\times\mathbf{P}` and a damping-like term                                 |
|                 |    :math:`\tau_{DL}\mathbf{m}\times(\mathbf{m}\times\mathbf{P})`, with polarization :math:`\mathbf{P}` |
|                 |    from ``sot_pol_vec`` or ``sot_site_file``. Default: ``N``.                                          |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sot_pol_vec    |    Value: three reals. Spin polarization direction :math:`\mathbf{P}` of the spin current for the      |
|                 |    spin-orbit torque (``do_sot Y``), used when ``sot_site_pol N``.                                     |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sot_field      |    Value: real. Strength :math:`\tau_{FL}` of the field-like spin-orbit torque term (``do_sot Y``).    |
|                 |    Default: ``0.0``.                                                                                   |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sot_damping    |    Value: real. Strength :math:`\tau_{DL}` of the damping-like spin-orbit torque term (``do_sot Y``).  |
|                 |    Default: ``0.0``.                                                                                   |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sot_site_pol   |    Value: Y/N. If ``Y``, read site-dependent spin-orbit torque polarization vectors from               |
|                 |    ``sot_site_file`` instead of the uniform ``sot_pol_vec``. Default: ``N``.                           |
+-----------------+--------------------------------------------------------------------------------------------------------+
|  sot_site_file  |    Value: file name. File with site-dependent SOT polarization vectors (``sot_site_pol Y``): one line  |
|                 |    per atom in the system with atom index and three components. Default: ``site_pol``.                 |
+-----------------+--------------------------------------------------------------------------------------------------------+


Geodesic nudged elastic band
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+-------------------+--------------------------------------------------------------------------------------------------------+
|  momfile_i        |    Value: file name. Moment file (same format as ``momfile``) giving the unit-cell moment directions   |
|                   |    of the *initial* state of a GNEB calculation. Used when ``initmag`` = 6, where the first ensemble   |
|                   |    (image) is set from this file; random noise of amplitude ``amp_rnd`` is added. Default:             |
|                   |    ``momfile_i``.                                                                                      |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  momfile_f        |    Value: file name. Moment file (same format as ``momfile``) giving the unit-cell moment directions   |
|                   |    of the *final* state of a GNEB calculation. Used when ``initmag`` = 6, where the last ensemble      |
|                   |    (image) is set from this file; random noise of amplitude ``amp_rnd`` is added. Default:             |
|                   |    ``momfile_f``.                                                                                      |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  spring           |    Value: real. Spring constant :math:`\kappa` between adjacent images in GNEB and CI-GNEB             |
|                   |    calculations. Default: ``0.5``.                                                                     |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  initpath         |    Value: integer. Initial guess for the path in the GNEB measurement phase (1=geodesic path between   |
|                   |    the initial and final states, 2=read the path from the file given by ``restartfile``). If the file  |
|                   |    for option 2 does not exist, a geodesic path is generated instead. Default: ``1``.                  |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  amp_rnd          |    Value: real. Amplitude of the random noise added to the moment directions of the initial and final  |
|                   |    states when they are set up (``initmag`` 6 or 7), and to the images read from file with             |
|                   |    ``initpath`` = 2. Default: ``0.0``.                                                                 |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  amp_rnd_path     |    Value: real. Amplitude of the random noise added to the intermediate images of a generated geodesic |
|                   |    path. Default: ``0.0``.                                                                             |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  min_algo         |    Value: integer. Algorithm used for the energy minimization (``ip_mode`` G) and for the (CI-)GNEB    |
|                   |    path optimization (1=velocity projection optimization, VPO). Default: ``1``.                        |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  min_itrmax       |    Value: integer. Maximum number of iterations in the energy minimization of the initial and final    |
|                   |    states (``ip_mode`` G). Default: ``10000000``.                                                      |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  mintraj_step     |    Value: integer. Number of iterations between writes of the convergence data (maximum force and      |
|                   |    energy of the initial and final states) during the energy minimization. Default: ``100``.           |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  min_ftol         |    Value: real. Convergence criterion (maximum force, in mRy) for the energy minimization of the       |
|                   |    initial and final states. Default: ``1e-9``.                                                        |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  mep_itrmax       |    Value: integer. Maximum number of iterations in the (CI-)GNEB minimum energy path (MEP) search.     |
|                   |    Default: ``10000000``.                                                                              |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  meptraj_step     |    Value: integer. Number of iterations between writes of the intermediate path and convergence        |
|                   |    information (``force_mep.<simid>.out``) during the (CI-)GNEB calculation. Default: ``100``.         |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  mep_ftol         |    Value: real. Convergence criterion (maximum GNEB force on any image, in mRy) for the GNEB           |
|                   |    calculation. Default: ``0.001``.                                                                    |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  mep_ftol_ci      |    Value: real. Convergence criterion (maximum force, in mRy) for the climbing-image (CI-GNEB)         |
|                   |    calculation. Default: ``1e-5``.                                                                     |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_gneb          |    Value: Y/N. Perform a GNEB calculation of the minimum energy path in the measurement phase          |
|                   |    (``mode`` G). If both ``do_gneb`` and ``do_gneb_ci`` are ``Y``, the plain GNEB is run first and the |
|                   |    CI-GNEB continues from its result. Default: ``Y``.                                                  |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_gneb_ci       |    Value: Y/N. Perform a climbing-image GNEB (CI-GNEB) calculation, which converges the highest-energy |
|                   |    image exactly to the saddle point. Default: ``N``.                                                  |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_norm_rx       |    Value: Y/N. Normalize the reaction coordinate in the energy output files (``en_path``,              |
|                   |    ``enfit_path``, ``en_sp``) so that it goes from 0 at the initial state to 1 at the final state.     |
|                   |    Default: ``N``.                                                                                     |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  vpo_dt           |    Value: real. Time step of the velocity projection optimization (VPO) used in the energy             |
|                   |    minimization and GNEB calculations. Default: ``0.01``.                                              |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  vpo_mass         |    Value: real. Mass of the point particle in the velocity projection optimization (VPO) algorithm.    |
|                   |    Default: ``1.0``.                                                                                   |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  sample_num       |    Value: integer. Number of points in the Hermite-polynomial interpolation of the energy along the    |
|                   |    path, written to ``enfit_path.<simid>.out``. Default: ``500``.                                      |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  en_zero          |    Value: character. Zero level of the energies along the path (``I``\ =energy of the initial state,   |
|                   |    ``F``\ =energy of the final state, ``N``\ =absolute energy). Default: ``N``.                        |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_hess_ini      |    Value: Y/N. Calculate the Hessian and its eigenvalues at the initial state after the GNEB           |
|                   |    calculation (needed e.g. for harmonic transition state theory). Default: ``N``.                     |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_hess_fin      |    Value: Y/N. Calculate the Hessian and its eigenvalues at the final state after the GNEB             |
|                   |    calculation. Default: ``N``.                                                                        |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_hess_sp       |    Value: Y/N. Calculate the Hessian and its eigenvalues at the saddle point found by the GNEB         |
|                   |    calculation. Default: ``N``.                                                                        |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  is_afm           |    Value: Y/N. Set to ``Y`` if the studied texture is antiferromagnetic; this changes how the volume   |
|                   |    of zero (Goldstone) modes is computed in the Hessian analysis. Default: ``N``.                      |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  eig_zero         |    Value: real. Threshold (in mRy) below which a Hessian eigenvalue is treated as zero in the Hessian  |
|                   |    analysis. Default: ``1e-6``.                                                                        |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  relaxed_if       |    Value: Y/N. When the path is read from file (``initpath`` = 2), ``Y`` keeps the current (relaxed)   |
|                   |    initial and final states and only reads the intermediate images from the file, while ``N`` reads    |
|                   |    all images including the end points. Default: ``Y``.                                                |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  fixed_if         |    Value: Y/N. ``Y`` keeps the end points of the path fixed during the (CI-)GNEB optimization; ``N``   |
|                   |    lets the end points move along energy isocontours. Default: ``Y``.                                  |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  prn_gneb_fields  |    Value: Y/N. Write the effective field on each site for every image to ``beff_<image>.<simid>.out``  |
|                   |    after the GNEB calculation. Default: ``N``.                                                         |
+-------------------+--------------------------------------------------------------------------------------------------------+


Wang-Landau sampling
^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_emin      |    Value: real. Lower bound of the energy window (total energy, in mRy) for Wang-Landau sampling       |
|               |    (``mode`` E). If either ``wl_emin`` or ``wl_emax`` is zero, both bounds are found automatically in  |
|               |    the initial phase by one-sided Monte Carlo minimization/maximization. The bound is finally scaled   |
|               |    by ``wl_lcut``. Default: ``0.0``.                                                                   |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_emax      |    Value: real. Upper bound of the energy window (total energy, in mRy) for Wang-Landau sampling.      |
|               |    Found automatically if either ``wl_emin`` or ``wl_emax`` is zero. The bound is finally scaled by    |
|               |    ``wl_hcut``. Default: ``0.0``.                                                                      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_gfac      |    Value: real. Prefactor applied to the difference of the logarithmic density of states in the        |
|               |    Wang-Landau acceptance probability; the final density of states is also multiplied by it. Default:  |
|               |    ``1.0``.                                                                                            |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_sigma     |    Value: real. Width of the triangular kernel used to broaden the histogram/DOS update, given as a    |
|               |    fraction of the number of histogram bins. Default: ``0.005``.                                       |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_lcut      |    Value: real. Scaling factor applied to the lower energy bound ``wl_emin`` to define the sampled     |
|               |    energy window. Default: ``0.975``.                                                                  |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_hcut      |    Value: real. Scaling factor applied to the upper energy bound ``wl_emax`` to define the sampled     |
|               |    energy window. Default: ``0.95``.                                                                   |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_nhist     |    Value: integer. Number of bins in the Wang-Landau energy histogram. If 0, it is set to the number   |
|               |    of OpenMP threads times the width of the energy window in mRy. Default: ``0``.                      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_maxt      |    Value: real. Maximum temperature (K) for the thermodynamic integration of the density of states     |
|               |    (output in ``wloutput.<simid>.out``). Default: ``1500.0``.                                          |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_mint      |    Value: real. Minimum temperature (K) for the thermodynamic integration of the density of states.    |
|               |    Default: ``1.0``.                                                                                   |
+---------------+--------------------------------------------------------------------------------------------------------+
|  wl_nloop     |    Value: integer. Number of Wang-Landau iterations; in each iteration the modification factor *f* is  |
|               |    reduced to the square root of the previous value. The run also stops when ``mcnstep`` sweeps are    |
|               |    reached. Default: ``20``.                                                                           |
+---------------+--------------------------------------------------------------------------------------------------------+


Spin-spiral minimization
^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_min          |    Value: real. Intended lower limit of the q-vector sweep in the spin-spiral minimizer. Note: this       |
|                  |    keyword is read, but currently has no effect in the code. Default: ``-1.0``.                           |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_max          |    Value: real. Intended upper limit of the q-vector sweep in the spin-spiral minimizer. Note: this       |
|                  |    keyword is read, but currently has no effect in the code. Default: ``1.0``.                            |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_type         |    Value: character. Type of spin spiral in the q-minimizer (``C``\ =cycloidal, the rotation plane        |
|                  |    contains q; ``H``\ =helical, the rotation plane is perpendicular to q). For any other value the spiral |
|                  |    plane is spanned by ``qm_nvec`` and ``qm_svec``. Default: ``N``.                                       |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_cellrot      |    Value: y/n. Instead of building pure spin spirals, rotate the initial magnetic configuration cell by   |
|                  |    cell (all atoms in a cell by the same angle :math:`2\pi\mathbf{q}\cdot\mathbf{r}`) about ``qm_nvec``.  |
|                  |    Default: ``N``.                                                                                        |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_rot          |    Value: y/n. Instead of building pure spin spirals, rotate each spin of the initial magnetic            |
|                  |    configuration by the angle :math:`2\pi\mathbf{q}\cdot\mathbf{r}` about ``qm_nvec``, giving spirals on  |
|                  |    top of an arbitrary (e.g. disordered) texture. Default: ``N``.                                         |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_oaxis        |    Value: y/n. With ``qm_rot`` or ``qm_cellrot``, choose the rotation axis perpendicular to the average   |
|                  |    magnetization instead of ``qm_nvec``. Default: ``N``.                                                  |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_qvec         |    Value: three reals. Spin-spiral wave vector of the q-minimizer. Note: this keyword is read, but        |
|                  |    currently has no effect in the code. Default: ``0 0 1``.                                               |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_svec         |    Value: three reals. Second vector spanning the spin-spiral rotation plane (normalized on input); the   |
|                  |    moments follow                                                                                         |
|                  |    :math:`\mathbf{n}\cos(2\pi\mathbf{q}\cdot\mathbf{r})+\mathbf{s}\sin(2\pi\mathbf{q}\cdot\mathbf{r})`.   |
|                  |    Overwritten when ``qm_type`` is ``C`` or ``H``. Default: ``0 0 0``.                                    |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_nvec         |    Value: three reals. First vector spanning the spin-spiral rotation plane (normalized on input), also   |
|                  |    used as the rotation axis with ``qm_rot``/``qm_cellrot``. Overwritten when ``qm_type`` is ``C`` or     |
|                  |    ``H``. Default: ``0 0 1``.                                                                             |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_relax        |    Value: Y/N. Relax each trial spin-spiral configuration with a short Monte Carlo run before its energy  |
|                  |    is evaluated. Default: ``N``.                                                                          |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_relax_mode   |    Value: character. Monte Carlo algorithm used for the relaxation with ``qm_relax`` (``M``\ =Metropolis, |
|                  |    ``H``\ =heat bath). Default: ``H``.                                                                    |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_relax_steps  |    Value: integer. Number of Monte Carlo sweeps in each relaxation with ``qm_relax``. Default: ``100``.   |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_relax_temp   |    Value: real. Temperature (K) of the Monte Carlo relaxation with ``qm_relax``. Default: ``0.001``.      |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_nstep        |    Value: integer. Intended number of steps of the q-vector sweep in the spin-spiral minimizer. Note:     |
|                  |    this keyword is read, but currently has no effect in the code. Default: ``1000``.                      |
+------------------+-----------------------------------------------------------------------------------------------------------+
|  qm_exclude      |    Value: integer N followed by N lines. Exclude atom types from the spin-spiral construction: the        |
|                  |    integer *N* is followed by *N* lines, each with one atom type whose moments are left unchanged.        |
|                  |    Default: ``0``.                                                                                        |
+------------------+-----------------------------------------------------------------------------------------------------------+


Spin ice
^^^^^^^^

.. tabularcolumns:: |l|l|

+----------------+--------------------------------------------------------------------------------------------------------+
|  vertexfile    |    Value: file name. File describing the vertex lattice for spin-ice simulations (``mode`` L, loop     |
|                |    algorithm). It is keyword based, with entries ``na_ver``, ``bas_ver`` (number, type and position of |
|                |    each vertex), ``vertex_cell``, ``ver_atom``, ``ver_ver`` and ``ver_sym``. Default: ``vertexfile``.  |
+----------------+--------------------------------------------------------------------------------------------------------+
|  prn_vertices  |    Value: Y/N. Write vertex (ice-rule) statistics of the spin-ice loop algorithm to                    |
|                |    ``vertex.<simid>.out``. Default: ``N``.                                                             |
+----------------+--------------------------------------------------------------------------------------------------------+
|  vertex_step   |    Value: integer. Number of steps between samplings of the vertex statistics when ``prn_vertices`` =  |
|                |    ``Y``. Default: ``1000``.                                                                           |
+----------------+--------------------------------------------------------------------------------------------------------+
|  vertex_buff   |    Value: integer. Number of samplings of the vertex statistics stored in the buffer before it is      |
|                |    written to file. Default: ``10``.                                                                   |
+----------------+--------------------------------------------------------------------------------------------------------+


Longitudinal spin fluctuations
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_lsf           |    Value: Y/N. Include longitudinal spin fluctuations (LSF) in Monte Carlo simulations, so that both   |
|                   |    direction and magnitude of the moments are sampled. Requires the LSF energy file ``lsffile`` and    |
|                   |    exchange parameters for ``conf_num`` moment configurations. Default: ``N``.                         |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  lsf_interpolate  |    Value: character. How exchange couplings and LSF energies are obtained for moment magnitudes        |
|                   |    between the configuration grid points (``Y``\ =linear interpolation, ``L``\ =nearest lower grid     |
|                   |    point, ``H``\ =nearest higher grid point, ``I``\ =average of the lower and higher grid points).     |
|                   |    Default: ``Y``.                                                                                     |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  lsf_field        |    Value: character. Which neighbours enter the LSF-modified exchange field (``T``\ =total, all        |
|                   |    exchange neighbours; ``L``\ =local, only the first neighbour shell). Default: ``T``.                |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  lsf_window       |    Value: real. Width of the trial moves of the moment magnitude in LSF Monte Carlo. A value between 0 |
|                   |    and 1 gives Gaussian trial moves with width ``lsf_window`` times the allowed moment range; a        |
|                   |    negative value draws the magnitude uniformly in the allowed range; a value of 1 or more uses the    |
|                   |    adaptive Monte Carlo step width instead. Default: ``0.05``.                                         |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  lsf_metric       |    Value: integer. Phase-space measure used in the LSF Monte Carlo acceptance (1=Murata-Doniach, i.e.  |
|                   |    unit weight; 2=Jacobian, weight :math:`(m_{\mathrm{old}}/m_{\mathrm{new}})^2`; other values give    |
|                   |    weight :math:`m_{\mathrm{old}}/m_{\mathrm{new}}`). Default: ``1``.                                  |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  conf_num         |    Value: integer. Number of moment-magnitude configurations for LSF. With ``conf_num`` > 1, one       |
|                   |    exchange file per configuration is read: the last character of the name given to ``exchange`` is    |
|                   |    replaced by the configuration number (1, 2, ...). Default: ``1``.                                   |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  gsconf_num       |    Value: integer. Index of the ground-state configuration for LSF, used e.g. to pick the exchange set |
|                   |    for adiabatic magnon spectra (AMS). If 0, the configuration with lowest LSF energy is selected when |
|                   |    reading ``lsffile``. Default: ``1``.                                                                |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  lsffile          |    Value: file name. File with the configuration-dependent LSF energies: ``conf_num`` lines, each with |
|                   |    the configuration index followed by two values (the on-site LSF energy and a scaling factor for the |
|                   |    exchange field). Default: ``lsffile``.                                                              |
+-------------------+--------------------------------------------------------------------------------------------------------+


Kinetic Monte Carlo
^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  do_kmc       |    Value: Y/N. Run kinetic Monte Carlo (KMC) for mobile particles (e.g. magnetic polarons) coupled to  |
|               |    the spin dynamics. Particle positions are read from ``kmc_posfile`` and hopping barriers from       |
|               |    ``barrfile``. Default: ``N``.                                                                       |
+---------------+--------------------------------------------------------------------------------------------------------+
|  kmc_method   |    Value: integer. KMC algorithm (1=standard KMC with Arrhenius rates from the barriers in             |
|               |    ``barrfile``). Default: ``1``.                                                                      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  do_efield    |    Value: character. Include an electric field that adds :math:`\mathbf{E}\cdot\Delta\mathbf{r}` to    |
|               |    the hopping barriers (``Y``\ =always, ``T``\ =only for the first ``time_efield`` steps, ``N``\ =no  |
|               |    field). Default: ``N``.                                                                             |
+---------------+--------------------------------------------------------------------------------------------------------+
|  efield       |    Value: three reals. Electric field vector for KMC; its dot product with the hop vector is added to  |
|               |    the barrier (in eV). Default: ``0 0 0``.                                                            |
+---------------+--------------------------------------------------------------------------------------------------------+
|  rate0        |    Value: real. Attempt frequency (1/s) of the KMC hopping, :math:`\Gamma=\nu_0\exp(-\Delta E/k_BT)`.  |
|               |    Default: ``0.0``.                                                                                   |
+---------------+--------------------------------------------------------------------------------------------------------+
|  barrfile     |    Value: file name. File with the KMC energy barriers (eV), in the same format as the exchange file:  |
|               |    site, neighbour site (plus chemical types for random alloys), the bond vector and the barrier.      |
|               |    Default: ``barrfile``.                                                                              |
+---------------+--------------------------------------------------------------------------------------------------------+
|  do_prn_kmc   |    Value: character. Print KMC particle information to ``kmc_info.<simid>.out`` (``Y``\ =every         |
|               |    ``kmc_step`` steps, ``D``\ =whenever a particle has moved, ``N``\ =no output). Default: ``N``.      |
+---------------+--------------------------------------------------------------------------------------------------------+
|  kmc_buff     |    Value: integer. Number of KMC samplings stored in the buffer before it is written to file. Default: |
|               |    ``10``.                                                                                             |
+---------------+--------------------------------------------------------------------------------------------------------+
|  kmc_step     |    Value: integer. Number of time steps between KMC output samplings when ``do_prn_kmc`` = ``Y``.      |
|               |    Default: ``100``.                                                                                   |
+---------------+--------------------------------------------------------------------------------------------------------+
|  time_efield  |    Value: integer. Number of time steps during which the electric field is applied when ``do_efield``  |
|               |    = ``T``. Default: ``0``.                                                                            |
+---------------+--------------------------------------------------------------------------------------------------------+
|  kmc_posfile  |    Value: file name. Position file for the KMC particles, in the same format as ``posfile`` (site,     |
|               |    type, coordinates; interpreted according to ``posfiletype``). Default: ``kmc_posfile``.             |
+---------------+--------------------------------------------------------------------------------------------------------+


Cluster embedding
^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+-------------------+--------------------------------------------------------------------------------------------------------+
|  do_cluster       |    Value: Y/N. Embed a cluster (e.g. an impurity cluster) into the host system. The cluster geometry,  |
|                   |    moments and interactions are read from the ``*_clus`` files and override those of the host for the  |
|                   |    cluster atoms. Default: ``N``.                                                                      |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  cell_clus        |    Value: 9 reals (3 vectors). The three lattice vectors of the cluster cell (read like ``cell``).     |
|                   |    Default: ``1 0 0, 0 1 0, 0 0 1``.                                                                   |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  ncell_clus       |    Value: three integers. Number of repetitions of the cluster cell along each cluster lattice vector. |
|                   |    Default: ``0 0 0``.                                                                                 |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  posfile_clus     |    Value: file name. Position file (same format as ``posfile``) for the atoms of the embedded cluster. |
|                   |    Atoms coinciding with host sites replace them; other atoms extend the system. Default:              |
|                   |    ``posfile_clus``.                                                                                   |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  momfile_clus     |    Value: file name. Moment file (same format as ``momfile``) for the cluster atoms. The moment        |
|                   |    magnitudes are always taken from it; the directions only with ``initmag`` = 3. Default:             |
|                   |    ``momfile_clus``.                                                                                   |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  exchange_clus    |    Value: file name. Exchange file (same format as ``exchange``) for the interactions between cluster  |
|                   |    atoms; these overwrite or extend the host couplings.                                                |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  anisotropy_clus  |    Value: file name. Anisotropy file (same format as ``anisotropy``) for the cluster atoms. Also       |
|                   |    switches on anisotropy for the whole system. Default: ``kfile_clus``.                               |
+-------------------+--------------------------------------------------------------------------------------------------------+
|  dm_clus          |    Value: file name. DMI file (same format as ``dm``) for the interactions between cluster atoms. Only |
|                   |    used if DMI is enabled for the host via ``dm``. Default: ``dmfile_clus``.                           |
+-------------------+--------------------------------------------------------------------------------------------------------+


Region optimization and adaptive time stepping
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  do_region_optimization            |    Value: Y/N. Speed up the effective-field calculation in regions where all spins of a unit cell and  |
|                                    |    its neighbours are nearly collinear, by reusing stored field 'constellations' (a coarse-graining    |
|                                    |    optimization of spin dynamics). Switched off automatically if too few such core atoms are found.    |
|                                    |    Default: ``N``.                                                                                     |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  region_optimization_rebuild_step  |    Value: integer. Number of time steps between rebuilds of the optimization regions when              |
|                                    |    ``do_region_optimization`` = ``Y``. Default: ``500``.                                               |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  glob_cos_thr                      |    Value: real. Cosine-similarity threshold for the region optimization: spins whose mutual            |
|                                    |    :math:`\cos\theta` is above this value are considered collinear. Default: ``0.99``.                 |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  do_printatomclass                 |    Value: Y/N. Write the atom classification of the region optimization (cell type, neighbour count    |
|                                    |    and moment) to ``unitcelldata.out`` each time the regions are built. Default: ``N``.                |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  do_adaptive_timestepping          |    Value: Y/N. Intended to adapt the time step of the measurement phase to the maximum Larmor          |
|                                    |    frequency of the system. Note: this keyword is read, but currently has no effect in the code.       |
|                                    |    Default: ``N``.                                                                                     |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  do_ip_adaptive_timestepping       |    Value: Y/N. Intended to adapt the time step of the initial phase to the maximum Larmor frequency of |
|                                    |    the system. Note: this keyword is read, but currently has no effect in the code. Default: ``N``.    |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  adaptive_timestep_interval        |    Value: integer. Intended number of steps between checks of the time step with adaptive time         |
|                                    |    stepping. Note: this keyword is read, but currently has no effect in the code. Default: ``100``.    |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  ip_adaptive_timestep_interval     |    Value: integer. Intended number of steps between checks of the time step with adaptive time         |
|                                    |    stepping in the initial phase. Note: this keyword is read, but currently has no effect in the code. |
|                                    |    Default: ``100``.                                                                                   |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  adapt_to_sc_ratio                 |    Value: integer. Intended number of spin-correlation sampling periods between recomputations of the  |
|                                    |    time step. Note: this keyword is read, but currently has no effect in the code. Default: ``1``.     |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  larmor_numrev                     |    Value: integer. Number of time steps per Larmor precession period used by the adaptive time         |
|                                    |    stepping. Note: this keyword is read, but currently has no effect in the code. Default: ``20``.     |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  larmor_thr                        |    Value: real. Relative change of the maximum Larmor frequency that triggers a new time step in       |
|                                    |    adaptive time stepping. Note: this keyword is read, but currently has no effect in the code.        |
|                                    |    Default: ``0.15``.                                                                                  |
+------------------------------------+--------------------------------------------------------------------------------------------------------+
|  totalsimtime                      |    Value: real. Total simulated time (s) to be kept fixed when the adaptive time stepping changes the  |
|                                    |    time step. Note: this keyword is read, but currently has no effect in the code. Default:            |
|                                    |    ``delta_t``.                                                                                        |
+------------------------------------+--------------------------------------------------------------------------------------------------------+


Spin-lattice dynamics
^^^^^^^^^^^^^^^^^^^^^


**Spin-lattice dynamics: couplings and lattice dynamics**

.. tabularcolumns:: |l|l|

+-----------------------+--------------------------------------------------------------------------------------------------------+
|  phonfile             |    Value: file name. External file with the ionic masses and the initial displacements and velocities  |
|                       |    of the atoms in the unit cell, used for lattice and spin-lattice dynamics. Each line contains       |
|                       |    ``isite ichem mass ux uy uz vx vy vz``: site number, chemical type, mass (in amu), displacement (in |
|                       |    Å) and velocity (in Å/s). Only read when ``do_ld Y``. Default: ``phonfile``.                        |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  do_ld                |    Value: Y/N. Enable lattice dynamics (``Y``\ =yes, ``N``\ =no). Must be set to ``Y`` for lattice     |
|                       |    dynamics (``mode P``) and spin-lattice dynamics (``mode R``) runs, since it triggers reading of     |
|                       |    ``phonfile`` and allocation of the stochastic forces for the ions. Default: ``N``.                  |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  lattdamp             |    Value: real. Damping constant for the ionic motion (Langevin thermostat), used in the               |
|                       |    Grønbech-Jensen-Farago Verlet integrator and to scale the stochastic thermal forces on the ions.    |
|                       |    Units kg/s. Default: ``0.0``.                                                                       |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  do_velrsc            |    Value: Y/N. Use the Bussi canonical velocity-rescaling thermostat for the ions (``Y``\ =yes,        |
|                       |    ``N``\ =no). The kinetic energy is rescaled towards the target temperature every ``velrsc_step``    |
|                       |    steps, after which the average momentum and displacement are set to zero. Default: ``N``.           |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  velrsc_step          |    Value: integer. Number of time steps between applications of the velocity-rescaling thermostat      |
|                       |    (``do_velrsc``). Default: ``100``.                                                                  |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  velrsc_taut          |    Value: real. Relaxation time of the Bussi velocity-rescaling thermostat, in units of the thermostat |
|                       |    application interval (``velrsc_step``). Default: ``0.5``.                                           |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  do_set_avrgp0        |    Value: Y/N. Set the average linear momentum of the ions to zero after every time step (``Y``\ =yes, |
|                       |    ``N``\ =no), removing drift of the centre of mass. Default: ``N``.                                  |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  do_set_avrgu0        |    Value: Y/N. Set the average ionic displacement to zero after every time step (``Y``\ =yes,          |
|                       |    ``N``\ =no). Default: ``N``.                                                                        |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  do_n3                |    Value: Y/N. Correct the on-site harmonic force constants so that Newton's third law (acoustic sum   |
|                       |    rule) is fulfilled, :math:`\Phi_{ii}=-\sum_{j\neq i}\Phi_{ij}` (``Y``\ =yes, ``N``\ =no). Default:  |
|                       |    ``N``.                                                                                              |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  ll                   |    Value: file name. External file with harmonic lattice force constants (LL coupling). Each line      |
|                       |    contains ``isite jsite rx ry rz`` followed by the nine components of the 3x3 force-constant tensor  |
|                       |    (with ``do_ralloy 1``: ``isite jsite ichem jchem rx ry rz`` + tensor). Bond vectors are interpreted |
|                       |    as in the ``exchange`` file (``maptype``, ``posfiletype``). Units mRy/Å\ :sup:`2`.                  |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  lll                  |    Value: file name. External file with third-order (anharmonic) lattice couplings (LLL). Each entry   |
|                       |    is a line ``isite jsite rx ry rz`` (with ``ichem jchem`` after the sites for random alloys)         |
|                       |    followed by three lines of nine numbers, giving the 3x3x3 coupling tensor. Units mRy/Å\ :sup:`3`.   |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  ml                   |    Value: file name. External file with bilinear spin-lattice couplings (ML, linear in spin and        |
|                       |    displacement). Each line contains ``isite jsite rx ry rz`` (with ``ichem jchem`` after the sites    |
|                       |    for random alloys) followed by the nine components of the 3x3 coupling tensor.                      |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  mml                  |    Value: file name. External file with spin-lattice couplings quadratic in the spins and linear in    |
|                       |    the displacements (MML), e.g. the displacement derivative of the exchange. Each entry is a line     |
|                       |    ``isite jsite rx ry rz`` (with ``ichem jchem`` after the sites for random alloys) followed by three |
|                       |    lines of nine numbers, giving the 3x3x3 coupling tensor. Units mRy/Å.                               |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  mml_scale            |    Value: real. Global scaling factor applied to all MML spin-lattice couplings after they are read.   |
|                       |    Default: ``1.0``.                                                                                   |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  mmll                 |    Value: file name. External file with spin-lattice couplings quadratic in both spins and             |
|                       |    displacements (MMLL). Each entry is a line ``isite jsite rx ry rz`` (with ``ichem jchem`` after the |
|                       |    sites for random alloys) followed by nine lines of nine numbers, giving the 3x3x3x3 coupling        |
|                       |    tensor. Units mRy/Å\ :sup:`2`.                                                                      |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  mml_diag             |    Value: T/F. Use only the diagonal part of the MML coupling tensor (an isotropic, Heisenberg-like    |
|                       |    spin-lattice coupling), which speeds up the evaluation of fields and forces (``T``\ =yes,           |
|                       |    ``F``\ =no). Default: ``F``.                                                                        |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  mml_ene_opt          |    Value: T/F. Intended to optimize the calculation of the ground-state MML energy. Note: this keyword |
|                       |    is read, but currently has no effect in the code. Default: ``F``.                                   |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  ll_phonopy           |    Value: file name. Read harmonic force constants from a phonopy ``FORCE_CONSTANTS`` file (first      |
|                       |    line: number of atoms; then, for each atom pair, a header line followed by the 3x3 tensor in        |
|                       |    eV/Å\ :sup:`2`, converted to mRy/Å\ :sup:`2`). The phonopy supercell coordinates are given in       |
|                       |    ``ll_phonopycoordfile``. These couplings override the ones from ``ll``.                             |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  ll_phonopycoordfile  |    Value: file name. File with the atomic positions of the phonopy supercell used with ``ll_phonopy``. |
|                       |    Each line contains an atom index followed by three direct coordinates (in units of the supercell).  |
|                       |    Default: ``ll_phonopycoordfile``.                                                                   |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  i0phonopy            |    Value: integer. Selects how ``ll_phonopy`` force constants are mapped. With 0 the phonopy data are  |
|                       |    used as is, which requires the UppASD supercell to be identical to the phonopy supercell; a nonzero |
|                       |    value instead builds coupling shells from the phonopy data within the cut-off radius                |
|                       |    ``radius_phonopy``. Default: ``0``.                                                                 |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  radius_phonopy       |    Value: real. Cut-off radius for the couplings taken from ``ll_phonopy`` when ``i0phonopy`` is       |
|                       |    nonzero, in units of the lattice constant of the unit cell. Default: ``1.0``.                       |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  scalefac_phonopy     |    Value: real. Ratio between the phonopy supercell and the unit cell (e.g. 6 for a 6x6x6 supercell),  |
|                       |    used to convert the supercell coordinates in ``ll_phonopycoordfile`` to unit-cell coordinates.      |
|                       |    Default: ``1.0``.                                                                                   |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  imp_epsilon          |    Value: real. Convergence criterion for the fixed-point iterations of the implicit midpoint          |
|                       |    spin-lattice solver (``SDEalgh`` 21/22 in ``mode R``). Default: ``1e-10``.                          |
+-----------------------+--------------------------------------------------------------------------------------------------------+
|  imp_max_count        |    Value: integer. Maximum number of fixed-point iterations per time step for the implicit midpoint    |
|                       |    spin-lattice solver (``SDEalgh`` 21/22 in ``mode R``). Default: ``20``.                             |
+-----------------------+--------------------------------------------------------------------------------------------------------+


**Spin-lattice dynamics: initialization and measurement**

.. tabularcolumns:: |l|l|

+--------------------+-----------------------------------------------------------------------------------------------------------+
|  initlatt          |    Value: integer. Initialization of the ionic displacements and velocities (1=small random displacements |
|                    |    with zero velocities, 3=displacements and velocities from ``phonfile``, 4=read from                    |
|                    |    ``lattrestartfile``). Default: ``4``.                                                                  |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  initimp           |    Value: real. Magnitude of the impurity magnetic moment assigned to the randomly selected sites when    |
|                    |    ``initexc I`` (vacancies/impurities) is used; 0 gives vacancies. Units :math:`\mu_B`. Default:         |
|                    |    ``0.0``.                                                                                               |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  lattrestartfile   |    Value: file name. Lattice restart file with ionic displacements and velocities, read when ``initlatt   |
|                    |    4``. Such files are written during the simulation as ``lattrestart.<simid>.out``. Default:             |
|                    |    ``lattrestart.dat``.                                                                                   |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  lattroteul        |    Value: integer. Global rotation of the initial ionic displacements and velocities (0=no rotation,      |
|                    |    1=rotate with the Euler angles ``lattrotang``, 2=first rotate the average displacement to the x-axis,  |
|                    |    then rotate with ``lattrotang``). Default: ``0``.                                                      |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  lattrotang        |    Value: three reals. Euler angles :math:`\phi`, :math:`\theta`, :math:`\psi` (x-convention, in degrees) |
|                    |    used for the rotation selected with ``lattroteul``. Default: ``0 0 0``.                                |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_lavrg          |    Value: Y/N. Print averages of the ionic displacements, velocities and lattice energies (``Y``\ =yes,   |
|                    |    ``N``\ =no) to ``lattaverages.<simid>.out``, ``lattmomenta.<simid>.out`` and                           |
|                    |    ``lattenergy.<simid>.out``. Default: ``Y``.                                                            |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_proj_lavrg     |    Value: Y/A/N. Print projected averages of ionic displacements and velocities to                        |
|                    |    ``lattprojavgs.<simid>.out`` (``Y``\ =per atom type, ``A``\ =per atom in the unit cell, ``N``\ =no).   |
|                    |    Requires ``do_lavrg Y``. Default: ``N``.                                                               |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_projch_lavrg   |    Value: Y/N. Print chemically projected averages of ionic displacements and velocities (random alloys)  |
|                    |    to ``lattprojchavrgs.<simid>.out`` (``Y``\ =yes, ``N``\ =no). Requires ``do_lavrg Y``. Default: ``N``. |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  lavrg_step        |    Value: integer. Number of time steps between samplings of the lattice averages. Default: ``100``.      |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  lavrg_buff        |    Value: integer. Number of samplings of the lattice averages stored in the buffer before it is written  |
|                    |    to file. Default: ``10``.                                                                              |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_ltottraj       |    Value: Y/N. Print the displacements and velocities of all ions (``Y``\ =yes, ``N``\ =no) to            |
|                    |    ``disp.<simid>.out``, together with ``gdisp.<simid>.out`` and the instantaneous positions in           |
|                    |    ``rcoord.<simid>.out``. Default: ``N``.                                                                |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  ltottraj_step     |    Value: integer. Number of time steps between samplings of the full lattice trajectory                  |
|                    |    (``do_ltottraj``). Default: ``1000``.                                                                  |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  ltottraj_buff     |    Value: integer. Number of samplings of the full lattice trajectory stored in the buffer before it is   |
|                    |    written to file. Default: ``10``.                                                                      |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  lntraj            |    Value: integer N followed by N lines. Number of individual ions whose trajectories are printed,        |
|                    |    followed by N lines ``atom step buffer`` giving the atom number, the sampling interval and the buffer  |
|                    |    size. Output goes to ``disptraj.<simid>.<n>.<m>.out``. Default: ``0``.                                 |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_ethermfield    |    Value: Y/N. Print the stochastic (thermal) forces on the ions to ``ethermfields.<simid>.out``          |
|                    |    (``Y``\ =yes, ``N``\ =no). Default: ``N``.                                                             |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  ethermfield_step  |    Value: integer. Number of time steps between samplings of the ionic thermal forces. Default: ``100``.  |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  ethermfield_buff  |    Value: integer. Number of samplings of the ionic thermal forces stored in the buffer before it is      |
|                    |    written to file. Default: ``10``.                                                                      |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_prn_eeff       |    Value: Y/N. Print the total effective force (field) acting on each ion to ``eefftot.<simid>.out``      |
|                    |    (``Y``\ =yes, ``N``\ =no). Default: ``N``.                                                             |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  eeff_step         |    Value: integer. Number of time steps between samplings of the total effective ionic force. Default:    |
|                    |    ``100``.                                                                                               |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  eeff_buff         |    Value: integer. Number of samplings of the total effective ionic force stored in the buffer before it  |
|                    |    is written to file. Default: ``10``.                                                                   |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_prn_einteff    |    Value: Y/N. Print the internal effective forces on the ions from the lattice and the mixed             |
|                    |    spin-lattice Hamiltonian to ``eintefftot.<simid>.out`` and ``einteffavrg.<simid>.out`` (``Y``\ =yes,   |
|                    |    ``N``\ =no). Default: ``N``.                                                                           |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  einteff_step      |    Value: integer. Number of time steps between samplings of the internal effective ionic forces.         |
|                    |    Default: ``100``.                                                                                      |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  einteff_buff      |    Value: integer. Number of samplings of the internal effective ionic forces stored in the buffer before |
|                    |    it is written to file. Default: ``10``.                                                                |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_phonspec       |    Value: Y/N. Calculate the adiabatic phonon dispersion from the harmonic force constants (``Y``\ =yes,  |
|                    |    ``N``\ =no), for the q-points given by ``qpoints``/``qfile``. Energies (meV) are written to            |
|                    |    ``phondisp.<simid>.out`` and eigenvectors to ``phonev.<simid>.out``. Only in ``mode P`` or ``R``.      |
|                    |    Default: ``N``.                                                                                        |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  do_phondos        |    Value: Y/N. Calculate the phonon density of states from the phonon spectrum (``Y``\ =yes, ``N``\ =no), |
|                    |    written to ``phondos.<simid>.out``. Requires ``do_phonspec Y``; the broadening and number of points    |
|                    |    are set by ``phondos_sigma`` and ``phondos_freq``. Default: ``N``.                                     |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  phondosfile       |    Value: file name. External file with a phonon density of states to be read instead of calculated (used |
|                    |    with ``do_phondos`` values other than ``Y``/``N``).                                                    |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  phondos_sigma     |    Value: real. Gaussian broadening used when calculating the phonon density of states (``do_phondos      |
|                    |    Y``).                                                                                                  |
+--------------------+-----------------------------------------------------------------------------------------------------------+
|  phondos_freq      |    Value: integer. Number of energy points in the calculated phonon density of states (``do_phondos Y``). |
+--------------------+-----------------------------------------------------------------------------------------------------------+


GPU acceleration
^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+-----------------------+----------------------------------------------------------------------------------------------------------+
|  gpu_mode             |    Value: integer. Legacy switch for the GPU implementation; ``gpu_mode 1`` is equivalent to ``do_gpu    |
|                       |    Y``. Other values leave the CPU code in use. Default: ``0``.                                          |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  do_gpu               |    Value: Y/N. Enable the GPU (CUDA or HIP) implementation (``Y``\ =yes, ``N``\ =no). Which parts run on |
|                       |    the GPU is controlled by ``do_gpu_llg``, ``do_gpu_mc``, ``do_gpu_measurements`` and                   |
|                       |    ``do_gpu_correlations``. Requires a GPU-enabled build. Default: ``N``.                                |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  gpu_rng              |    Value: integer. Random number generator used on the GPU (0=default cuRAND/hipRAND generator,          |
|                       |    1=XORWOW, 2=MRG32K3A, 3=MTGP32). Default: ``0``.                                                      |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  gpu_rng_seed         |    Value: integer. Seed for the GPU random number generator. If 0, the seed is taken from the current    |
|                       |    time. Default: ``0``.                                                                                 |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  gpu_mc_bf            |    Value: Y/N. Use the brute-force GPU Monte Carlo kernel (``Y``\ =yes, ``N``\ =no), in which all spins  |
|                       |    are updated simultaneously, instead of the default update over independent sublattices. Default:      |
|                       |    ``N``.                                                                                                |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  do_gpu_llg           |    Value: Y/N. Run spin dynamics (``mode S``/``ip_mode S``) on the GPU when ``do_gpu Y`` (``Y``\ =yes,   |
|                       |    ``N``\ =no). Default: ``Y``.                                                                          |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  do_gpu_mc            |    Value: Y/N. Run Monte Carlo (``mode``/``ip_mode`` M, H, I, L, W, D) on the GPU when ``do_gpu Y``      |
|                       |    (``Y``\ =yes, ``N``\ =no). Default: ``N``.                                                            |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  do_gpu_correlations  |    Value: Y/N. Calculate the spin correlation functions (``do_sc``) on the GPU when ``do_gpu Y``         |
|                       |    (``Y``\ =yes, ``N``\ =no). Default: ``N``.                                                            |
+-----------------------+----------------------------------------------------------------------------------------------------------+
|  do_gpu_measurements  |    Value: Y/N. Perform measurements (averages, energies, trajectories etc.) on the GPU during GPU        |
|                       |    simulations (``Y``\ =yes, ``N``\ =no). Default: ``Y``.                                                |
+-----------------------+----------------------------------------------------------------------------------------------------------+


Performance and debugging
^^^^^^^^^^^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+------------------+---------------------------------------------------------------------------------------------------------+
|  do_sparse       |    Value: Y/N. Evaluate the effective field with sparse linear algebra (``Y``\ =yes, ``N``\ =no).       |
|                  |    Supports Heisenberg exchange, DMI and tensorial exchange plus external fields only, and is used in   |
|                  |    the CPU spin-dynamics driver. Default: ``N``.                                                        |
+------------------+---------------------------------------------------------------------------------------------------------+
|  do_reduced      |    Value: Y/N. Store the Hamiltonian couplings only for the atoms of one unit cell instead of for all   |
|                  |    atoms (``Y``\ =yes, ``N``\ =no), which reduces memory use. Only valid when all equivalent atoms have |
|                  |    identical couplings (e.g. periodic, non-alloyed systems). Default: ``N``.                            |
+------------------+---------------------------------------------------------------------------------------------------------+
|  block_size      |    Value: integer. Number of cells per block along each direction used when numbering the atoms and     |
|                  |    building the neighbour map, to improve memory locality. Changes the order of the atoms. Default:     |
|                  |    ``1``.                                                                                               |
+------------------+---------------------------------------------------------------------------------------------------------+
|  block_size_x    |    Value: integer. Number of cells along the first lattice vector in each macrocell (used with          |
|                  |    macrocell dipolar fields, ``do_dip 2``, or ``do_macro_cells``). Default: ``1``.                      |
+------------------+---------------------------------------------------------------------------------------------------------+
|  block_size_y    |    Value: integer. Number of cells along the second lattice vector in each macrocell. Default: ``1``.   |
+------------------+---------------------------------------------------------------------------------------------------------+
|  block_size_z    |    Value: integer. Number of cells along the third lattice vector in each macrocell. Default: ``1``.    |
+------------------+---------------------------------------------------------------------------------------------------------+
|  do_storeham     |    Value: 0/1. Save a binary copy of the exchange Hamiltonian to ``hamiltonian.<simid>.bin`` (1=yes,    |
|                  |    0=no). Default: ``0``.                                                                               |
+------------------+---------------------------------------------------------------------------------------------------------+
|  do_meminfo      |    Value: 0/1. Write a log of all memory allocations and deallocations to the file ``meminfo`` (1=yes,  |
|                  |    0=no). Default: ``0``.                                                                               |
+------------------+---------------------------------------------------------------------------------------------------------+
|  evolveout       |    Value: integer. Intended to print debug information from the time evolution. Note: this keyword is   |
|                  |    read, but currently has no effect in the code. Default: ``0``.                                       |
+------------------+---------------------------------------------------------------------------------------------------------+
|  heisout         |    Value: integer. Intended to print debug information from the Heisenberg Hamiltonian. Note: this      |
|                  |    keyword is read, but currently has no effect in the code. Default: ``0``.                            |
+------------------+---------------------------------------------------------------------------------------------------------+
|  do_hoc_debug    |    Value: 0/1. Print verbose debug information when setting up the neighbour maps for higher-order      |
|                  |    (lattice and spin-lattice) couplings (1=yes, 0=no). Default: ``0``.                                  |
+------------------+---------------------------------------------------------------------------------------------------------+
|  metatype        |    Value: integer. Assign meta types to atoms based on their coordination, used for type-projected      |
|                  |    correlation functions (0=use the ordinary atom types, 1=atoms with fewer neighbours than the maximum |
|                  |    for their type get a separate type, 2=two meta types: fully coordinated and under-coordinated        |
|                  |    atoms). Default: ``0``.                                                                              |
+------------------+---------------------------------------------------------------------------------------------------------+
|  metanumb        |    Value: integer. Treat each cell along non-periodic directions as distinct basis atoms (meta numbers) |
|                  |    in the adiabatic magnon spectra (AMS) calculation, for finite systems (0=no, nonzero=yes). Not       |
|                  |    available for random alloys. Default: ``0``.                                                         |
+------------------+---------------------------------------------------------------------------------------------------------+
|  multiscale      |    Value: file name. Enable the partitioned-domain atomistic-continuum multiscale mode and read the     |
|                  |    setup from the given configuration file (see the :math:`\mu`\ ASD manual). Used together with ``mode |
|                  |    MS``/``ip_mode MS``.                                                                                 |
+------------------+---------------------------------------------------------------------------------------------------------+
|  prn_multiscale  |    Value: T/F. Print information from the multiscale setup (``T`` or ``1``\ =yes, otherwise no).        |
|                  |    Default: ``F``.                                                                                      |
+------------------+---------------------------------------------------------------------------------------------------------+


Legacy keywords
^^^^^^^^^^^^^^^

.. tabularcolumns:: |l|l|

+---------------+--------------------------------------------------------------------------------------------------------+
|  mcavrg_step  |    Value: integer. Legacy sampling interval for Monte Carlo averages. Note: this keyword is read, but  |
|               |    currently has no effect in the code. Default: ``0``.                                                |
+---------------+--------------------------------------------------------------------------------------------------------+
|  mcavrg_buff  |    Value: integer. Legacy buffer size for Monte Carlo averages. Note: this keyword is read, but        |
|               |    currently has no effect in the code. Default: ``0``.                                                |
+---------------+--------------------------------------------------------------------------------------------------------+
|  mompar       |    Value: integer. Parametrization of the magnitude of the magnetic moments during the simulation      |
|               |    (0=fixed magnitude, 1=\ :math:`m=m_0\vert{}m_z\vert{}`, 2=\ :math:`m=m_0 m_z^2`). Default: ``0``.   |
+---------------+--------------------------------------------------------------------------------------------------------+
