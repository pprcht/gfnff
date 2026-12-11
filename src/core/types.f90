! ──────────────────────────────────────────────────────────────────────────────
! This file is part of gfnff.
!
! Copyright (C) 2023-2026 Philipp Pracht
!
! gfnff is free software: you can redistribute it and/or modify it under
! the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! gfnff is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with gfnff. If not, see <https://www.gnu.org/licenses/>.
! ──────────────────────────────────────────────────────────────────────────────
!> The original (unmodified) source code can be found under the GNU LGPL 3.0 license
!> Copyright (C) 2019-2020 Sebastian Ehlert, Sebastian Spicher, Stefan Grimme
!> at https://github.com/grimme-lab/xtb
! ──────────────────────────────────────────────────────────────────────────────

!> Topological data for force field type calculations and neighbor lists
module gfnff_data_types
  use iso_fortran_env,only:wp => real64,sp => real32
  implicit none
  private

  !> public types and routines
  public :: TCell
  public :: TGFFTopology
  public :: TGFFNeighbourList,new
  public :: TGFFData,init
  public :: TDispersionData,initgffdispersion
  public :: TGFFGenerator
  public :: TGFFUserInput

! ══════════════════════════════════════════════════════════════════════════════

  !> Optional user-provided inputs that steer the GFN-FF setup.
  !> This type is intentionally a generic "bundle": further fields (additional
  !> hints from the host program) can be added here without having to touch the
  !> initialization call signatures, since it travels as part of gfnff_data.
  type :: TGFFUserInput
    !> User-defined fragment index per atom (size = nat).
    !> When allocated, GFN-FF will NOT form any bonds (and hence no angles,
    !> torsions, hydrogen bonds, ...) between atoms that carry different
    !> fragment indices. This lets the host program enforce a chemically
    !> correct fragmentation (e.g. host + guest) instead of relying on the
    !> automatic, distance-based detection. Atoms sharing the same index are
    !> treated normally; the value 0 simply denotes one further ("rest") group.
    integer,allocatable :: fraglist(:)
    !> Host-supplied atomic reference charges (size = nat). When allocated, they
    !> are summed over each fragment during setup to define the integer
    !> per-fragment net-charge constraint (topo%qfrag) used by the EEQ model.
    !> Lets the host feed e.g. CEH charges to assign the correct charge to each
    !> fragment instead of relying on GFN-FF's limited auto-detection.
    real(wp),allocatable :: refq(:)
    !> Host-supplied charge-constraint groups (size = nat). When allocated,
    !> they REPLACE the bonded fragments as the groups of the EEQ net-charge
    !> constraint: each group keeps the integer charge obtained by summing refq
    !> over its atoms, so refq is required. Unlike fraglist, the groups do not
    !> restrict bonding at all; bonds across groups are formed as usual. This
    !> is what xtb does for PDB input, where every residue keeps its formal
    !> charge while the peptide bonds are kept. Molecular systems only.
    integer,allocatable :: chrggrp(:)
    !> Host-supplied molecular graph, (nat,nat) integer bond orders. A nonzero
    !> element declares a bond between the two atoms. When allocated it
    !> REPLACES the distance-based bond perception outright, for every force
    !> field version, so the host can define connectivity that the geometry
    !> does not support -- a flat 2D sketch, or an unstructured atom soup.
    !>
    !> The magnitude is the formal bond order. It is validated and stored but
    !> NOT consumed: GFN-FF derives its own pi bond orders from a Hueckel
    !> treatment of the perceived pi system, and harmonic2020 uses only the
    !> bond list. Only the zero/nonzero pattern has any effect today.
    !>
    !> Must be square, symmetric, non-negative and zero on the diagonal, with
    !> no atom carrying more than TNeigh%numnb-1 bonds. Molecular systems only.
    integer,allocatable :: bondmat(:,:)
  end type TGFFUserInput

! ══════════════════════════════════════════════════════════════════════════════

  !> Periodic cell / lattice data for a given system
  type :: TCell
    integer :: npbc = 0                !> Number of periodic dimensions (0=molecule, 1/2/3=periodic)
    logical :: pbc(3) = .false.        !> Which Cartesian dimensions are periodic
    real(wp) :: lattice(3,3) = 0.0_wp  !> Direct lattice vectors (columns), in Bohr
    real(wp) :: rec_lat(3,3) = 0.0_wp  !> Reciprocal lattice vectors (columns), in 1/Bohr (with 2pi factor, G = 2π * A^{-T} * n)
    real(wp) :: volume = 0.0_wp        !> Unit-cell volume, in Bohr^3

    !> geometry the Wigner-Seitz image assignment is pinned to; the images
    !> themselves are searched on demand, see wsc_images
    real(wp),allocatable :: wsc_xyz(:,:)
  contains
    procedure :: init => init_cell
    procedure :: init_wsc
  end type TCell

! ══════════════════════════════════════════════════════════════════════════════

  !> Data for the dispersion contribution
  type :: TDispersionData

    !> Damping parameters
    real(wp) :: s6 = 1.0_wp
    real(wp) :: s8 = 0.0_wp
    real(wp) :: s10 = 0.0_wp
    real(wp) :: a1 = 0.0_wp
    real(wp) :: a2 = 0.0_wp
    real(wp) :: s9 = 0.0_wp
    integer  :: alp = 16

    !> Weighting factor for Gaussian interpolation
    real(wp) :: wf = 0.0_wp

    !> Charge steepness
    real(wp) :: g_a = 0.0_wp

    !> Charge height
    real(wp) :: g_c = 0.0_wp

    !> Reference data for the dispersion
    integer,allocatable :: atoms(:)
    integer,allocatable :: nref(:)
    integer,allocatable :: ncount(:,:)
    real(wp),allocatable :: cn(:,:)
    real(wp),allocatable :: q(:,:)
    real(wp),allocatable :: alpha(:,:,:)
    real(wp),allocatable :: c6(:,:,:,:)

  end type TDispersionData

! ══════════════════════════════════════════════════════════════════════════════

  !> Topology information for a given system
  type :: TGFFTopology

    !> some reference files
    character(len=:),allocatable :: filename
    character(len=:),allocatable :: refcharges

    !number of terms
    integer  :: nbond
    integer  :: nangl
    integer  :: ntors
    integer  :: nstors
    integer  :: nathbH
    integer  :: nathbAB
    integer  :: natxbAB
    integer  :: nbatm
    integer  :: nfrag
    integer  :: maxsystem   ! max. number of fragmentsfor hessian
    integer  :: bond_hb_nr  ! number of unique AH...B HB/bond terms
    integer  :: b_max      ! number of B atoms per unique AH bond

    !numbers that are rewritten, so must be stored for allocation
    integer  :: nbond_blist
    integer  :: nbond_vbond
    integer  :: nangl_alloc
    integer  :: ntors_alloc

    !> file type read
    integer  :: read_file_type

    !> lists
    integer,allocatable ::     hyb(:)   ! hybridization of every atom
    integer,allocatable ::  blist(:,:)   ! bonded atoms
    integer,allocatable ::  alist(:,:)   ! angles
    integer,allocatable ::  tlist(:,:)   ! torsions
    integer,allocatable :: b3list(:,:)   ! bond atm
    integer,allocatable :: sTorsl(:,:)
    !-----------------------------------------------
    integer,allocatable :: nr_hb(:)      ! Nr. of H bonds per O-H or N-H bond
    integer,allocatable :: bond_hb_AH(:,:) ! A, H atoms in bonds that are also part of HBs
    integer,allocatable :: bond_hb_B(:,:,:)  ! B atoms in bonds that are also part of HBs
    integer,allocatable :: bond_hb_Bn(:)   ! Nr. of B atoms for one AH bond pair
    !-----------------------------------------------
    integer,allocatable :: hbatABl(:,:)  ! AB atoms for HB
    integer,allocatable :: xbatABl(:,:)  ! AB atoms for XB
    integer,allocatable :: hbatHl(:,:)    ! H  atoms for HB
    integer,allocatable :: fraglist(:)   ! atoms in molecular fragments (for EEQ)

    !> potential parameters used in energy-gradient routine
    real(wp),allocatable:: vbond(:,:)     ! bonds
    real(wp),allocatable:: vangl(:,:)     ! angles
    real(wp),allocatable:: vtors(:,:)     ! torsions
    real(wp),allocatable:: chieeq(:)      ! atomic ENs for EEQ
    real(wp),allocatable:: gameeq(:)      ! atomic gamma for EEQ
    real(wp),allocatable:: alpeeq(:)      ! atomic alpha for EEQ, squared
    !> non-bonded exponent per atom pair, packed lower triangle (index lin).
    !> Everything that used to make this depend on the cell index lives in
    !> hhrep below, so the third dimension it used to carry is gone.
    real(wp),allocatable:: alphanb(:)
    !> H...H repulsion scaling by bond count, indexed by bpair. The exponent
    !> of an H...H pair is alphanb(ij)*hhrep(bpair); for every other element
    !> combination the scaling is already folded into alphanb.
    real(wp) :: hhrep(0:5) = 1.0_wp
    real(wp),allocatable:: qa(:)          ! estimated atomic charges (fixed and obtained from topology EEQ)
    real(wp),allocatable:: refq(:)        ! optional host-supplied atomic reference charges; summed per fragment -> qfrag
    integer,allocatable :: chrggrp(:)     ! optional host-supplied EEQ charge-constraint groups (1..n); copied to fraglist in gfnff_ini
    real(wp),allocatable:: xyze0(:,:)     ! atom xyz, starting geom. (for Efield energy)
    real(wp),allocatable:: zetac6(:)      ! D4 scaling factor product
    real(wp),allocatable:: qfrag(:)       ! fragment charge (for EEQ)
    real(wp),allocatable:: hbbas(:)       ! HB donor atom basicity
    real(wp),allocatable:: hbaci(:)       ! HB acceptor atom acidity
    integer,allocatable:: hb_mapABH(:)    ! mapping of indices from all atoms to only AB and H separately
    logical,allocatable:: isABH(:)        ! logical set to true if the atom is part of a hydrogen bond
    integer :: hb_mapNAB                  ! number of AB atoms that are part of a hydrogen bond
    integer :: hb_mapNH                   ! number of H atoms that are part of a hydrogen bond

    integer,allocatable  :: ispinsyst(:,:)
    integer,allocatable  :: nspinsyst(:)
    integer               :: nsystem

    type(TDispersionData) :: dispm

  contains

    procedure :: zero

  end type TGFFTopology

! ══════════════════════════════════════════════════════════════════════════════

  !> Neighbourlist storage
  type :: TGFFNeighbourList
    logical :: initialized = .false.
    integer :: nhb1
    integer :: nhb2
    integer :: nxb
    !> atomic charges (obtained from EEQ)
    real(wp),allocatable :: q(:)
    !> atom xyz, used to check for HB list update
    real(wp),allocatable :: hbrefgeo(:,:)
    !> HBs loose
    integer,allocatable :: hblist1(:,:)
    real(wp),allocatable :: hbe1(:) ! energies of HB bonds
    !> HBs bonded
    integer,allocatable :: hblist2(:,:)
    real(wp),allocatable :: hbe2(:)
    !> XBs
    integer,allocatable :: hblist3(:,:)
    real(wp),allocatable :: hbe3(:)
  end type TGFFNeighbourList

  interface new
    module procedure :: newGFFNeighbourList
  end interface

! ══════════════════════════════════════════════════════════════════════════════

  !> Parametrisation data for the force field
  type :: TGFFData

    !> repulsion scaling
    real(wp) :: repscaln
    real(wp) :: repscalb

    !> bend/tors angle damping
    real(wp) :: atcuta
    real(wp) :: atcutt

    !> bend/tors nci angle damping for HB term
    real(wp) :: atcuta_nci
    real(wp) :: atcutt_nci

    !> damping HB
    real(wp) :: hbacut
    real(wp) :: hbscut

    !> damping XB
    real(wp) :: xbacut
    real(wp) :: xbscut

    !> damping HB/XB
    real(wp) :: hbalp

    !> damping HB/XB
    real(wp) :: hblongcut
    real(wp) :: hblongcut_xb

    !> charge scaling HB/XB
    real(wp) :: hbst
    real(wp) :: hbsf
    real(wp) :: xbst
    real(wp) :: xbsf

    !> HB AH-B
    real(wp) :: xhaci_globabh

    !> HB AH-O=C
    real(wp) :: xhaci_coh

    !> acidity
    real(wp) :: xhaci_glob

    !> HB AH-B
    real(wp) :: hbabmix

    !> new parameter for neighbour angle
    real(wp) :: hbnbcut

    !> new parameter for HB NCI angle term
    real(wp) :: tors_hb

    !> new parameter for HB NCI torsion term
    real(wp) :: bend_hb

    !> new parameter for FC scaling of bonds in HB
    real(wp) :: vbond_scale

    !> max CN cut-off
    real(wp) :: cnmax

    !> D3 scaling
    real(wp) :: dispscale

    !> Constant data
    real(wp),allocatable :: en(:)
    real(wp),allocatable :: rad(:)
    real(wp),allocatable :: rcov(:)
    integer,allocatable :: metal(:)
    integer,allocatable :: group(:)
    integer,allocatable :: normcn(:)

    !> rep alpha bond
    real(wp),allocatable :: repa(:)
    real(wp),allocatable :: repan(:)

    !> prefactor (Zval), 3atm bond term
    real(wp),allocatable :: repz(:)
    real(wp),allocatable :: zb3atm(:)

    !> HB/XB
    real(wp),allocatable :: xhaci(:)
    real(wp),allocatable :: xhbas(:)
    real(wp),allocatable :: xbaci(:)

    !> EN dep. in EEQ.
    real(wp),allocatable :: chi(:)
    real(wp),allocatable :: gam(:)
    real(wp),allocatable :: cnf(:)
    real(wp),allocatable :: alp(:)

    !> Elem. bond param.
    real(wp),allocatable :: bond(:)

    !> Elem. angular param.
    real(wp),allocatable :: angl(:)

    !> Elem. angular param.
    real(wp),allocatable :: angl2(:)

    !> Elem. torsion param_alloc.
    real(wp),allocatable :: tors(:)

    !> Elem. torsion param.
    real(wp),allocatable :: tors2(:)

    !> BJ radii set in gnff_ini()
    real(wp),allocatable :: d3r0(:)

  end type TGFFData

  !> Initialize a new instance of the parametrisation data
  interface init
    module procedure :: initGFFData
  end interface init

! ══════════════════════════════════════════════════════════════════════════════

  !> Generator for the force field topology
  type TGFFGenerator

    !> when is an angle close to linear ? (GEODEP)
    !  for metals values closer to 170 (than to 160) are better
    real(wp) :: linthr

    !> skip torsion and bending if potential is small
    real(wp) :: fcthr

    !> R threshold in Angstroem for cov distance estimated used in apprx EEQ
    real(sp) :: tdist_thr

    !> important bond determination threshold, large values yield more 1.23
    real(wp) :: rthr

    !> decrease if a metal is present, larger values yield smaller CN
    real(wp) :: rthr2

    !> change of R0 for topo with charge qa
    !  larger values yield smaller CN for metals in particular
    real(wp) :: rqshrink

    !> H charge (qa) threshold for H in HB list 18
    real(wp) :: hqabthr

    !> AB charge (qa) threshold for AB in HB list
    !  - avoids HBs with positive atoms,
    !  - larger val. better for S30L but worse in PubChem RMSD checks
    real(wp) :: qabthr

    !> Parameter
    real(wp) :: srb1
    real(wp) :: srb2
    real(wp) :: srb3

    !> change of non-bonded rep. with q(topo)
    real(wp) :: qrepscal

    !> change of non-bonded rep. with CN
    real(wp) :: nrepscal

    !> HH repulsion
    real(wp) :: hhfac
    real(wp) :: hh13rep
    real(wp) :: hh14rep
    real(wp) :: bstren(9)

    !> bend FC change with polarity
    real(wp) :: qfacBEN

    !> torsion FC change with polarity
    real(wp) :: qfacTOR

    !> tors FC 3-ring
    real(wp) :: fr3

    !> tors FC 4-ring
    real(wp) :: fr4

    !> tors FC 5-ring
    real(wp) :: fr5

    !> tors FC 6-ring
    real(wp) :: fr6

    !> bonds
    real(wp) :: torsf(8)

    !> small bend corr.
    real(wp) :: fbs1

    !> bonded ATM scal
    real(wp) :: batmscal

    !> Shifts
    real(wp) :: mchishift

    !> gen shift
    real(wp) :: rabshift

    !> XH
    real(wp) :: rabshifth

    !> hypervalent
    real(wp) :: hyper_shift

    !> heavy
    real(wp) :: hshift3
    real(wp) :: hshift4
    real(wp) :: hshift5

    !> group 1+2 metals
    real(wp) :: metal1_shift

    !> TM
    real(wp) :: metal2_shift

    !> main group metals
    real(wp) :: metal3_shift

    !> eta bonded
    real(wp) :: eta_shift

    !> Charge Param
    real(wp) :: qfacbm(0:4)

    !> bond charge dependent
    real(wp) :: qfacbm0

    !> topo dist scaling
    real(wp) :: rfgoed1

    !> Hückel Param
    !  decrease Hueckel off-diag for triple bonds because they are less well conjugated 1.4
    real(wp) :: htriple

    !> increase pot depth depending on P
    real(wp) :: hueckelp2

    !> diagonal element change with qa
    real(wp) :: hueckelp3

    !> diagonal element relative to C
    real(wp) :: hdiag(17)

    !> Huckel off-diag constants
    real(wp) :: hoffdiag(17)

    !> iteration mixing
    real(wp) :: hiter

    !> diagonal qa dep.
    real(wp) :: hueckelp

    !> ref P value R shift
    real(wp) :: bzref

    !> ref P value k stretch
    real(wp) :: bzref2

    !> 2el diag shift
    real(wp) :: pilpf

    !> the Hückel iterations can diverge so take only a few steps
    real(wp) :: maxhiter

    !> D3 Param
    real(wp) :: d3a1

    !> D3
    real(wp) :: d3a2

    !> mixing of sp^n with sp^n-1
    real(wp) :: split0

    !> mixing of sp^n with sp^n-1
    real(wp) :: split1

    !> str ring size dep.
    real(wp) :: fringbo

    !> three coord. heavy eq. angle
    real(wp) :: aheavy3

    !> four coord. heavy eq. angle
    real(wp) :: aheavy4
    real(wp) :: bsmat(0:3,0:3)

    !> max CN cut-off
    real(wp) :: cnmax

  end type TGFFGenerator

! ══════════════════════════════════════════════════════════════════════════════
! ══════════════════════════════════════════════════════════════════════════════
contains  !> MODULE PROCEDURES START HERE
! ══════════════════════════════════════════════════════════════════════════════
! ══════════════════════════════════════════════════════════════════════════════

  subroutine zero(self)
    class(TGFFTopology),intent(out) :: self

    self%nbond = 0
    self%nangl = 0
    self%ntors = 0
    self%nathbH = 0
    self%nathbAB = 0
    self%natxbAB = 0
    self%nbatm = 0
    self%nfrag = 0
    self%maxsystem = 0
    self%bond_hb_nr = 0
    self%b_max = 0

    self%nbond_blist = 0
    self%nbond_vbond = 0
    self%nangl_alloc = 0
    self%ntors_alloc = 0

    self%read_file_type = 0

  end subroutine zero

! ──────────────────────────────────────────────────────────────────────────────

  !> Initialize new instance for the neighbourlist
  subroutine newGFFNeighbourList(self,n,nhb1,nhb2,nxb)
    type(TGFFNeighbourList),intent(out) :: self
    integer,intent(in) :: n
    integer,intent(in) :: nhb1
    integer,intent(in) :: nhb2
    integer,intent(in) :: nxb
    self%initialized = .true.
    self%nhb1 = nhb1
    self%nhb2 = nhb2
    self%nxb = nxb
    allocate (self%q(n),source=0.0_wp)
    allocate (self%hbrefgeo(3,n),source=0.0_wp)
    allocate (self%hblist1(5,self%nhb1),source=0)
    allocate (self%hblist2(5,self%nhb2),source=0)
    allocate (self%hblist3(5,self%nxb),source=0)
    allocate (self%hbe1(self%nhb1),source=0.0_wp)
    allocate (self%hbe2(self%nhb2),source=0.0_wp)
    allocate (self%hbe3(self%nxb),source=0.0_wp)
  end subroutine newGFFNeighbourList

! ──────────────────────────────────────────────────────────────────────────────

  !> Initialize a new instance of the parametrisation data
  subroutine initGFFData(self,ndim)

    !> Instance of the parametrisation data
    type(TGFFData),intent(out) :: self

    !> Dimension for allocating space
    integer,intent(in) :: ndim

    allocate (self%en(ndim))
    allocate (self%rad(ndim))
    allocate (self%metal(ndim))
    allocate (self%group(ndim))
    allocate (self%normcn(ndim))
    allocate (self%rcov(ndim))

    allocate (self%repa(ndim))
    allocate (self%repan(ndim))

    allocate (self%repz(ndim))
    allocate (self%zb3atm(ndim))

    allocate (self%xhaci(ndim))
    allocate (self%xhbas(ndim))
    allocate (self%xbaci(ndim))

    allocate (self%chi(ndim))
    allocate (self%gam(ndim))
    allocate (self%cnf(ndim))
    allocate (self%alp(ndim))

    allocate (self%bond(ndim))

    allocate (self%angl(ndim))

    allocate (self%angl2(ndim))

    allocate (self%tors(ndim))

    allocate (self%tors2(ndim))

    allocate (self%d3r0(ndim*(1+ndim)/2))

  end subroutine initGFFData

! ──────────────────────────────────────────────────────────────────────────────

  subroutine initGFFDispersion(self)
    type(TDispersionData),intent(out) :: self
    integer :: elem,ref,freq

    elem = 118
    ref = 7
    freq = 23

    allocate (self%atoms(elem),source=0)
    allocate (self%nref(elem),source=0)
    allocate (self%ncount(ref,elem),source=0)
    allocate (self%cn(ref,elem),source=0.0_wp)
    allocate (self%q(ref,elem),source=0.0_wp)
    allocate (self%alpha(freq,ref,elem),source=0.0_wp)
    allocate (self%c6(ref,ref,elem,elem),source=0.0_wp)

    self%g_a = 3.0_wp
    self%g_c = 2.0_wp
    self%wf = 6.0_wp

    self%a1 = 0.8000000_wp
    self%a2 = 4.6000000_wp
    self%s8 = 2.8500000_wp

  end subroutine initGFFDispersion

! ──────────────────────────────────────────────────────────────────────────────

  subroutine init_cell(self,lattice,npbc)
    class(TCell) :: self
    real(wp),intent(in) :: lattice(3,3)
    integer,intent(in),optional :: npbc

    if (present(npbc)) then
      self%npbc = npbc
    end if
    self%lattice = lattice
    if (self%npbc > 0) then
      self%pbc(1:self%npbc) = .true.
    end if
    !> cell volume = |det(lattice)| via cofactor expansion along first row
    self%volume = abs(lattice(1,1)*(lattice(2,2)*lattice(3,3)-lattice(3,2)*lattice(2,3)) &
                         & -lattice(1,2)*(lattice(2,1)*lattice(3,3)-lattice(3,1)*lattice(2,3)) &
                         & +lattice(1,3)*(lattice(2,1)*lattice(3,2)-lattice(3,1)*lattice(2,2)))
    !> reciprocal lattice = 2π * inverse transpose of lattice
    !> rec_lat(:,i) = 2π * (a_j x a_k) / V, computed via cofactor matrix / V
    !> matches xtb convention: G = 2π * A^{-T} * n, required by the Ewald summation routines
    block
      real(wp),parameter :: tpi = 2.0_wp*acos(-1.0_wp)
      self%rec_lat(1,1) = tpi*(lattice(2,2)*lattice(3,3)-lattice(3,2)*lattice(2,3))/self%volume
      self%rec_lat(2,1) = tpi*(lattice(3,2)*lattice(1,3)-lattice(1,2)*lattice(3,3))/self%volume
      self%rec_lat(3,1) = tpi*(lattice(1,2)*lattice(2,3)-lattice(2,2)*lattice(1,3))/self%volume
      self%rec_lat(1,2) = tpi*(lattice(2,3)*lattice(3,1)-lattice(3,3)*lattice(2,1))/self%volume
      self%rec_lat(2,2) = tpi*(lattice(3,3)*lattice(1,1)-lattice(1,3)*lattice(3,1))/self%volume
      self%rec_lat(3,2) = tpi*(lattice(1,3)*lattice(2,1)-lattice(2,3)*lattice(1,1))/self%volume
      self%rec_lat(1,3) = tpi*(lattice(2,1)*lattice(3,2)-lattice(3,1)*lattice(2,2))/self%volume
      self%rec_lat(2,3) = tpi*(lattice(3,1)*lattice(1,2)-lattice(1,1)*lattice(3,2))/self%volume
      self%rec_lat(3,3) = tpi*(lattice(1,1)*lattice(2,2)-lattice(2,1)*lattice(1,2))/self%volume
    end block
  end subroutine init_cell

  subroutine init_wsc(self,nat,at,xyz)
    !***********************************************************************
    !* Pin the Wigner-Seitz image assignment to this geometry.
    !*
    !* This used to build a table of the nearest images of every atom pair,
    !* 3*27*nat**2 integers, of which barely one entry per pair was ever
    !* used. The images are cheap to find when they are needed, so all that
    !* has to be kept is the geometry they are found from. Which image is
    !* nearest is a discrete choice the gradient does not differentiate, so
    !* it must not follow the atoms; pinning it here reproduces what
    !* tabulating it once did.
    !***********************************************************************
    class(TCell) :: self
    integer,intent(in) :: nat,at(nat)
    real(wp),intent(in) :: xyz(3,nat)
    if (allocated(self%wsc_xyz)) deallocate (self%wsc_xyz)
    allocate (self%wsc_xyz(3,nat))
    self%wsc_xyz(:,:) = xyz(:,:)
  end subroutine init_wsc

! ══════════════════════════════════════════════════════════════════════════════
end module gfnff_data_types
