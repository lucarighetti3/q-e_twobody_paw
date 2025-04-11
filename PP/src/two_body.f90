!
! Copyright (C) 2001-2013 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!

PROGRAM total_integral_paw
  ! This is the program that calculates the total integral of the two-body system
  ! We calculate it in the KS or WF basis? 

  USE kinds,              ONLY : DP
  USE io_global,          ONLY : stdout, ionode, ionode_id
  USE becmod,             ONLY : allocate_bec_type, deallocate_bec_type, bec_type
  USE uspp,               ONLY : okvan,nkb
  USE wvfct,              ONLY : nbnd, wg
  USE io_files,           ONLY : prefix, tmp_dir, restart_dir
  USE environment,        ONLY : environment_start, environment_end
  USE mp_global,          ONLY : mp_startup
  
  IMPLICIT NONE

  INTEGER :: num_bands
  CHARACTER (len=256) :: outdir, outdir_old
  INTEGER :: ios
  LOGICAL :: needwf = .TRUE.
  INTEGER, ALLOCATABLE :: band_indexes(:)
  TYPE(bec_type) :: becpsi  
  
  COMPLEX(DP):: one_center_integral, pw_integral
  COMPLEX(DP), ALLOCATABLE:: total_integral(:,:,:,:)

  ! define namelist, which contains the input from file
  NAMELIST / two_body_int / outdir, prefix, outdir_old, num_bands
  
  ! initialise environment
  !
  CALL mp_startup ( )
  !
  CALL environment_start ( 'TWO_BODY_INT' )
  !
  !   set default values for variables in namelist
  !
  prefix = 'pwscf'
  CALL get_environment_variable('ESPRESSO_TMPDIR', outdir )
  IF ( trim( outdir ) == ' ' ) outdir = './'
  outdir_old = ''
  num_bands = 0
  
  !
  ios = 0

  ! read the file two_body_int.in which contains the namelist
  IF ( ionode )  THEN
    ! Check command-line arguments for -i[nput] "file name"
    CALL input_from_file ( )
    ! Read the file 
    READ (5, two_body_int, iostat = ios)
    !
    tmp_dir = trimcheck (outdir)
  ENDIF
  
  CALL mp_bcast (ios, ionode_id, intra_image_comm )
  IF (ios /= 0) CALL errore ('total_integral_paw', 'reading two_body_int namelist', abs (ios) )

   !
   ! ... Broadcast variables
   !
  CALL mp_bcast( tmp_dir,              ionode_id, intra_image_comm )
  CALL mp_bcast( prefix,               ionode_id, intra_image_comm )
  CALL mp_bcast( outdir_old,           ionode_id, intra_image_comm )
  CALL mp_bcast( num_bands,           ionode_id, intra_image_comm )
  !CALL mp_bcast( band_indexes,         ionode_id, intra_image_comm )  
   
  ! INTIALIZATION of variables
   ! Reads xml data file produced by pw.x, performs initializations related to the contents of the xml file
   ! If needwf=.true performs wavefunction-related initialization as well
  CALL read_file_new ( needwf )

  IF ( wfc_is_collected ) THEN
    !
    WRITE( stdout, '(5x,A)') &
         'Reading collected wavefunction,'

  ! compute the overlap between the projectors and the pseudo wavefunctions (PW part) : becpsi(nbeta,nbnd)
  !! \(\langle\beta|\phi\rangle\)

  ! Allocate the overlap becpsi
  CALL allocate_bec_type( nkb, nbnd, becpsi )

  ! allow this to be specified in the input file
  ! indexes of the integral 
  ALLOCATE(band_indexes(num_bands))
  band_indexes = (/ 1,2 /)
  
  ALLOCATE(total_integral(num_bands,num_bands,num_bands,num_bands))  
  total_integral = 0.0_DP
  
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
            CALL pw_int(becpsi, band_indexes)

        ! compute the total integral of the two-body system by adding the one center integral and the plane wave integral
        ! sum over k-points is done here
            total_integral (a_bnd, b_bnd, c_bnd, d_bnd) = total_integral(a_bnd, b_bnd, c_bnd, d_bnd) + wk(ik) * (one_center_integral + pw_integral)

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