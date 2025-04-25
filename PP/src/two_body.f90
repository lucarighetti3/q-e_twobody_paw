!
! Copyright (C) 2001-2013 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

PROGRAM total_integral_paw
  ! This is the program that calculates the total integral of the two-body system
  ! We calculate it in the WF basis 

  USE kinds,              ONLY : DP
  USE io_global,          ONLY : stdout, ionode, ionode_id
  USE becmod,             ONLY : allocate_bec_type, deallocate_bec_type, bec_type
  USE uspp,               ONLY : okvan,nkb
  USE wvfct,              ONLY : nbnd, wg
  USE io_files,           ONLY : prefix, tmp_dir
  USE environment,        ONLY : environment_start, environment_end
  USE mp_global,          ONLY : mp_startup
  USE two_body_module     ONLY : one_center_int, pw_int  
  
  IMPLICIT NONE
  TYPE(bec_type) :: becpsi  
  INTEGER : a_bnd, b_bnd, c_bnd, d_bnd, a_ind, b_ind, c_ind, d_ind
  
  COMPLEX(DP):: one_center_integral, pw_integral
  INTEGER, ALLOCATABLE :: band_indexes(:)
  COMPLEX(DP), ALLOCATABLE:: total_integral(:,:,:,:), Vcoulomb(:,:,:,:)
  
  ! initialise environment
  !
  CALL mp_startup ()
  !
  CALL environment_start ( 'TWO_BODY_INT' )
  !
  CALL setup_var()
  ! read the variables from the input file
  ! and setup all the kcw varibales needed for the calculation


  ! compute the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi(nbeta,nbnd)
  !! \(\langle\beta|\phi\rangle\)

  ! Allocate the overlap becpsi
  CALL allocate_bec_type( nkb, nbnd, becpsi )

  ! allow this to be specified in the input file
  ! indexes of the integral 
  ALLOCATE(band_indexes(num_bands))
  band_indexes = (/ 1,2 /)
  
  ALLOCATE(total_integral(num_bands,num_bands,num_bands,num_bands)) 
  ALLOCATE(Vcoulomb(num_bands,num_bands,num_bands,num_bands))  
  total_integral = 0.0_DP
  Vcoulomb = 0.0_DP
  
  ! loop over the k-points
  DO ik = 1, nks
    CALL compute_becpsi(ik, becpsi)
    
    ! loop over the band indexes
    DO a_ind = 1, num_bands
      a_bnd = band_indexes(a_ind)
      DO b_ind = 1, num_bands
        b_bnd = band_indexes(b_ind)
        DO c_ind = 1, num_bands
          c_bnd = band_indexes(c_ind) 
          DO d_ind = 1, num_bands
            d_bnd = band_indexes(d_ind)

            WRITE( stdout, '(5x,A,I4,A,I4)') 'computing integral for ik=', ik, ' a_bnd=', a_bnd
          ! compute the one center integral of the two-body system: Vˆ1 - \tilde{V}ˆ1
            CALL one_center_int(becpsi, a_bnd, b_bnd, c_bnd, d_bnd, one_center_integral)

          ! compute the plane wave integral of the two-body system
            CALL pw_int(a_bnd, b_bnd, c_bnd, d_bnd, num_bands, pw_integral)

            CALL write_coulomb()

        ! compute the total integral of the two-body system by adding the one center integral and the plane wave integral
        ! sum over k-points is done here
            ! only pw_integral 
            Vcoulomb(a_bnd, b_bnd, c_bnd, d_bnd) = Vcoulomb(a_bnd, b_bnd, c_bnd, d_bnd) + pw_integral
            total_integral (a_bnd, b_bnd, c_bnd, d_bnd) = total_integral(a_bnd, b_bnd, c_bnd, d_bnd) + one_center_integral + pw_integral

          ENDDO
        ENDDO
      ENDDO
    ENDDO
  ENDDO


  ! deallocate becpsi
  CALL deallocate_bec_type(becpsi)

  !DEALLOCATE(total_integral)

  CALL environment_end ( 'TWO_BODY_INT' )
  !
  CALL stop_pp

END PROGRAM total_integral_paw


SUBROUTINE setup_var()
  ! This subroutine initializes and read the variables used in the program
  ! It is called at the beginning of the program
  USE kinds,              ONLY : DP
  USE io_global,          ONLY : stdout, ionode, ionode_id
  USE io_files,           ONLY : prefix, tmp_dir
  USE control_flags,      ONLY : iverbosity
  USE mp_global,          ONLY : intra_image_comm
  USE mp_pools,           ONLY : npool
  USE mp,                ONLY : mp_bcast
  USE control_lr,         ONLY : lrpa

  USE control_kcw
  USE kcw_readin

  IMPLICIT NONE 
  
  INTEGER :: num_bands
  CHARACTER(LEN=256), EXTERNAL :: trimcheck
  INTEGER             :: ios 
  CHARACTER (LEN=256) :: outdir
  LOGICAL :: needwf = .TRUE.
  


  ! define namelist, which contains the input from file
  NAMELIST / two_body_int / outdir, prefix, num_bands, read_unitary_matrix, &
                            kcw_iverbosity,l_vcut, assume_isolated, spin_component, & 
                            mp1, mp2, mp3, lrpa, io_sp, io_real_space, irr_bz, use_wct, get_coulomb
!

  !! outdir          : directory where input, output, temporary files reside 
  !! prefix          : the prefix of files produced by pwscf
  !! read_unitary_matrix  : if true the unitary matrix relating KS to localized orbital is read
  !! kcw_iverbosity  : level of verbosity. Form 0 (only relevant infos) to 2 (almost everything) 
  !! l_vcut          : IF true the Gygi-Baldereschi scheme is used to deal with the q->0 divergence in the Coulomb integrals
  !! assume_isolated : scheme to deal with the long rage of Coulomnb for isolated systems (as in PWscf)
  !! spin_component  : set the spin component we are looking at (same as the one from Wannir90) 
  !! mp*             : Monhkost-Pack grid, need to be consistent with PW and W90
  !! lrpa            : If true the response of the system is evaluated at the RPA level (no xc contribution) 
  !! get_coulomb     : TRUE triggers the calculation of the HXC kernel matrix elements. 
  !! irr_bz          : Use the symmetries to calculate screening coefficients and koopmans hamiltonian
  !! use_wct         : When irr_bz=.true., it allows to check a symmetry is respected upon a translation into a unit cell  with R=/0
  !! io_sp           : write/read wannier orbital densities in single precision to save disk space
  !! io_real_space   : write/read wannier orbital densities in real space (space consuming but more robust when restart)

  CALL get_environment_variable( 'ESPRESSO_TMPDIR', outdir )
  IF ( trim( outdir ) == ' ' ) outdir = './'
  prefix              = 'pwscf'
  lrpa                =.FALSE.
  homo_only           =.FALSE.
  read_unitary_matrix =.FALSE.
  kcw_iverbosity       = 1
  spin_component      = 1
  mp1                 = -1
  mp2                 = -1
  mp3                 = -1
  get_coulomb         = .FALSE.
  l_vcut              = .FALSE.
  assume_isolated     = 'none'
  io_sp               = .FALSE.
  io_real_space       = .FALSE.
  irr_bz              = .FALSE.
  use_wct             = .FALSE.
  !
  !
  IF ( ionode )  THEN
     !
     CALL input_from_file ( )
     !
     READ (5, two_body_int, iostat = ios)
     !
     tmp_dir = trimcheck (outdir)
     !
  ENDIF
  !
  !
    !
  CALL mp_bcast (ios, ionode_id, intra_image_comm )
  IF (ios /= 0) CALL errore ('total_integral_paw', 'reading two_body_int namelist', abs (ios) )

   !
   ! ... Broadcast variables
   !
  CALL mp_bcast( tmp_dir, ionode_id, intra_image_comm )
  CALL mp_bcast( prefix, ionode_id, intra_image_comm )
  CALL mp_bcast( outdir_old,ionode_id, intra_image_comm )
  CALL mp_bcast( num_bands,ionode_id, intra_image_comm )
  CALL mp_bcast( read_unitary_matrix, ionode_id, intra_image_comm )
  CALL mp_bcast( kcw_iverbosity, ionode_id, intra_image_comm )
  CALL mp_bcast( l_vcut, ionode_id, intra_image_comm )
  CALL mp_bcast( assume_isolated, ionode_id, intra_image_comm )
  CALL mp_bcast( spin_component, ionode_id, intra_image_comm )
  CALL mp_bcast( mp1, ionode_id, intra_image_comm )
  CALL mp_bcast( mp2, ionode_id, intra_image_comm )
  CALL mp_bcast( mp3, ionode_id, intra_image_comm ) 
  CALL mp_bcast( lrpa, ionode_id, intra_image_comm )
  CALL mp_bcast( io_sp, ionode_id, intra_image_comm )
  CALL mp_bcast( io_real_space, ionode_id, intra_image_comm )
  CALL mp_bcast( irr_bz, ionode_id, intra_image_comm )
  CALL mp_bcast( use_wct, ionode_id, intra_image_comm )
  CALL mp_bcast( get_coulomb, ionode_id, intra_image_comm )

  
  !INTIALIZATION of variables
  ! Reads xml data file produced by pw.x, performs initializations related to the contents of the xml file
  ! If needwf=.true performs wavefunction-related initialization as well
  CALL read_file_new ( needwf )

  IF ( wfc_is_collected ) THEN
    ! Read the collected wavefunction
    WRITE( stdout, '(5x,A)') &
         'Reading collected wavefunction,'
  ENDIF

END SUBROUTINE setup_var
  
SUBROUTINE write_coulomb()
    USE kinds,                ONLY : DP
    USE control_kcw,          ONLY : Vcoulomb, Wcoulomb
    USE control_kcw,          ONLY : spin_component, get_coulomb, irvect_shifted
    USE control_kcw,          ONLY : num_wann, nqstot, num_R
    USE noncollin_module,     ONLY : nspin_mag
    !
    IMPLICIT NONE
    !
    INTEGER              ::    iun_coulomb
    CHARACTER(len=1024)  ::    filename  
    INTEGER              ::    iwann, jwann, ir, is
    INTEGER              ::    spin_index
    
    !
    !
      filename = 'barecoulomb.txt'
      iun_coulomb = 237 
      OPEN (iun_coulomb, file = filename)
    
      
      WRITE(iun_coulomb, '(3I7)') irvect_shifted(:, ir) 
      DO awann=1, num_wann
        DO bwann=1, num_wann
          DO iwann=1, num_wann
            DO jwann=1, num_wann
              DO is = 1, nspin_mag !one for spin component, other for non spin component
                WRITE(iun_coulomb, '(3I5, 3X, 2ES24.16)') iwann, jwann, spin_index(is), &
                real(Vcoulomb(is, ir, jwann, iwann)), aimag(Vcoulomb(is, ir, jwann, iwann)) 
              END DO!is
            END DO!jwann
          END DO!iwann
        END DO
      END DO
      CLOSE(iun_coulomb)
      !
      !
      iun_coulomb = 238 
    !
END SUBROUTINE write_coulomb
