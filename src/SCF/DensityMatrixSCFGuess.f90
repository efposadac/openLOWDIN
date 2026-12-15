!!******************************************************************************
!!        This code is part of LOWDIN Quantum chemistry package
!!
!!        this program has been developed under direction of:
!!
!!        Prof. A REYES' Lab. Universidad Nacional de Colombia
!!                http://www.qcc.unal.edu.co
!!        Prof. R. FLORES' Lab. Universidad de Guadalajara
!!                http://www.cucei.udg.mx/~robertof
!!
!!                Todos los derechos reservados, 2013
!!
!!******************************************************************************

!>
!! @brief  Clase estatica que contiene los procedimientos para construir
!!           matrices de densidad iniciales relevantes en procesos tipo SCF
!! @author S. A. Gonzalez
!! <b> Creation data : </b> 02-16-11
!! <b> History change: </b>
!!   - <tt> 2011-02-15 </tt>: Fernando Posada ( efposadac@unal.edu.co )
!!        -# Adapta el modulo para su inclusion en Lowdin
module DensityMatrixSCFGuess_
  use MolecularSystem_
  use Matrix_
  use Vector_
  use WaveFunction_
  use String_
  use Exception_
  implicit none

  public &
    DensityMatrixSCFGuess_getGuess

  private

contains

  !>
  !! @brief Obtiene la matriz de densidad inicial
  subroutine DensityMatrixSCFGuess_getGuess(speciesID, hcoreMatrix, overlapMatrix, transformationMatrix, densityMatrix, orbitals, printInfo, system)
    implicit none
    integer, intent(in) :: speciesID
    type(Matrix), intent(in) :: hcoreMatrix
    type(Matrix), intent(in) :: overlapMatrix
    type(Matrix), intent(in) :: transformationMatrix
    type(Matrix), intent(inout) :: densityMatrix
    type(Matrix), intent(inout) :: orbitals
    logical, intent(in) :: printInfo

    type(Vector) :: orbital_occupations
    type(MolecularSystem), optional, target :: system
    type(MolecularSystem), pointer :: molSys

    type(Matrix) :: guessMatrix, auxMatrix
    character(30) :: nameOfSpecies, symbolOfSpecies
    integer(8) :: orderOfMatrix, occupationNumber
    logical :: existPlain, existBinnary, readSuccess
    character(50) :: guessType
    character(50) :: wfnFile
    character(50) :: arguments(20)
    integer :: wfnUnit
    character(50) :: auxString
    integer :: state
    integer :: i, j, k, ktrial, kprev
    real(8) :: normCheck

    if (present(system)) then
      molSys => system
    else
      molSys => MolecularSystem_instance
    end if

    orderOfMatrix = MolecularSystem_getTotalnumberOfContractions(speciesID, molSys)
    nameOfSpecies = molSys%species(speciesID)%name
    symbolOfSpecies = molSys%species(speciesID)%symbol
    occupationNumber = MolecularSystem_getOcupationNumber(speciesID, molSys)
    readSuccess = .false.

    arguments(2) = nameOfSpecies
    arguments(1) = "COEFFICIENTS"

    call Matrix_constructor(orbitals, int(orderOfMatrix, 8), int(orderOfMatrix, 8), 0.0_8)

    readSuccess = .false.
    !! read orbitals from external file
    if (CONTROL_instance%READ_FCHK) then
      wfnFile = trim(CONTROL_instance%INPUT_FILE)//trim(symbolOfSpecies)//".fchk"
      call MolecularSystem_readFchk(wfnFile, orbitals, densityMatrix, nameOfSpecies, readSuccess)

    else if (CONTROL_instance%READ_COEFFICIENTS) then
      wfnUnit = 30
      wfnFile = trim(CONTROL_instance%INPUT_FILE)//"plainvec"
      inquire (FILE=wfnFile, EXIST=existPlain)
      if (existPlain) then
        open (unit=wfnUnit, file=trim(wfnFile), status="old", form="formatted")
        orbitals = Matrix_getFromFile(unit=wfnUnit, rows=int(orderOfMatrix, 8), &
                                      columns=int(orderOfMatrix, 8), binary=.false., arguments=arguments(1:2), failContinue=.true.)
        readSuccess = orbitals%wasRead
        close (wfnUnit)
      else
        wfnFile = trim(CONTROL_instance%INPUT_FILE)//"vec"
        inquire (FILE=wfnFile, EXIST=existBinnary)
        if (existBinnary) then
          open (unit=wfnUnit, file=trim(wfnFile), status="old", form="unformatted")
          orbitals = Matrix_getFromFile(unit=wfnUnit, rows=int(orderOfMatrix, 8), &
                                        columns=int(orderOfMatrix, 8), binary=.true., arguments=arguments(1:2), failContinue=.true.)
          readSuccess = orbitals%wasRead
          close (wfnUnit)
        end if ! existBinary
      end if ! existplain
    else if ( CONTROL_instance%READ_NATURAL_ORBITALS ) then

       wfnUnit = 29
       wfnFile = trim(CONTROL_instance%INPUT_FILE)//"Matrices.ci"

       call Vector_constructor(orbital_occupations, int(orderOfMatrix,8), 0.0_8 )

       open(unit = wfnUnit, file=trim(wfnFile), status="old", form="formatted")
       do state = 1, CONTROL_instance%CI_NUMBER_OF_STATES
           write(auxString,*) state
           arguments(1) = "NATURALORBITALS"//trim(adjustl(auxString)) 
           orbitals = Matrix_getFromFile(unit= wfnUnit, rows= int(orderOfMatrix,8), &
                columns = int(orderOfMatrix,8), arguments=arguments(1:2))
             readSuccess=orbitals%wasRead

           arguments(1) = "OCCUPATIONS"//trim(adjustl(auxString)) 
           call Vector_getFromFile(unit= wfnUnit, elementsNum = int(orderOfMatrix,8), &
                arguments=arguments(1:2), output = orbital_occupations  )

       end do

       close(wfnUnit)

    end if ! check files

    !! if no external orbitals are provide, then compute initial guess
    if (readSuccess .and. printInfo) print *, "Combination coefficients for ", trim(symbolOfSpecies), " were read from ", trim(wfnFile)

    if (.not. readSuccess) then
      call Matrix_constructor(orbitals, orderOfMatrix, orderOfMatrix, 0.0_8)
      if (molSys%species(speciesID)%isElectron) then
        guessType = CONTROL_instance%SCF_ELECTRONIC_TYPE_GUESS
      else
        guessType = CONTROL_instance%SCF_NONELECTRONIC_TYPE_GUESS
      end if

      if (printInfo) write (*, '(A13, A6, A28, A10)') &
        "Usign ", trim(guessType), " density guess for species: ", trim(symbolOfSpecies)

      select case (trim(String_getUppercase(guessType)))

      case ("ONES")
        do i = 1, orderOfMatrix
          densityMatrix%values(i, i) = 1.0_8
        end do
        return

      case ("HCORE")
        call DensityMatrixSCFGuess_hcore(speciesID, hcoreMatrix, transformationMatrix, orbitals)

      !case( "HUCKEL" )
      ! call DensityMatrixSCFGuess_huckel( densityMatrix, speciesID )

      case default
        call DensityMatrixSCFGuess_exception(ERROR, "the selected guess method for "//symbolOfSpecies//" is not implemented", "at program SCF module DensityMatrixSCFGuess")

      end select
    end if

    if (CONTROL_instance%DEBUG_SCFS) then
      print *, "Guess orbitals for", nameOfSpecies
      call Matrix_show(orbitals)
    end if

    call Matrix_copyConstructor(guessMatrix, orbitals)
    !! Segment for fractional occupations: introduce fractional occupation
    if (trim(symbolOfSpecies) == trim(CONTROL_instance%IONIZE_SPECIES(1))) then
      do i = 1, size(CONTROL_instance%IONIZE_MO)
        if (CONTROL_instance%IONIZE_MO(i) .gt. 0 .and. CONTROL_instance%MO_FRACTION_OCCUPATION(i) .lt. 1.0_8) then
          if (printInfo) write (*, "(A,F6.2,A,I5,A,A)") "Removing ", (1.0 - CONTROL_instance%MO_FRACTION_OCCUPATION(i))*100, &
            " % of the density associated with orbital No. ", CONTROL_instance%IONIZE_MO(i), " of ", trim(symbolOfSpecies)
          guessMatrix%values(:, CONTROL_instance%IONIZE_MO(i)) = guessMatrix%values(:, CONTROL_instance%IONIZE_MO(i))*sqrt(CONTROL_instance%MO_FRACTION_OCCUPATION(i))
        end if
      end do
    end if

    !! build density matrix from orbitals coefficients
    call Matrix_constructor(densityMatrix, int(orderOfMatrix, 8), int(orderOfMatrix, 8), 0.0_8)
    call Matrix_constructor(auxMatrix, int(orderOfMatrix, 8), int(orderOfMatrix, 8), 0.0_8)

    kprev=0
    do k = 1, occupationNumber
       !Check if the orbital that's going to be added is not full of zeros! 
       !if it fails, try the next orbital
       do ktrial = kprev+1, orderOfMatrix
          do i = 1, orderOfMatrix
             do j = 1, orderOfMatrix
                auxMatrix%values(i, j) = guessMatrix%values(i, ktrial)*guessMatrix%values(j, ktrial)
             end do
          end do
          normCheck = sum(transpose(auxMatrix%values)*overlapMatrix%values)
          ! print *, "kt, normCheck", ktrial, normCheck
          if (abs(normCheck) .gt. CONTROL_instance%DOUBLE_ZERO_THRESHOLD) then
             kprev=ktrial
             exit
          end if
          if (ktrial == orderOfMatrix) call Exception_sendWarning ("All the guess eigenvectors are zero! for species "//trim(nameOfSpecies), "at DensityMatrixSCFGuess_getGuess")
       end do
       do i = 1, orderOfMatrix
          do j = 1, orderOfMatrix
             densityMatrix%values(i, j) = densityMatrix%values(i, j) + guessMatrix%values(i, ktrial)*guessMatrix%values(j, ktrial)
          end do
       end do
    end do

    !! multiply density matrix by orbital occupations
    densityMatrix%values = densityMatrix%values*MolecularSystem_getEta(speciesID, molSys)

    !! do alpha-beta density mixed for spin breaking systems
    if (CONTROL_instance%BUILD_MIXED_DENSITY_MATRIX .and. (trim(nameOfSpecies) == "E-ALPHA" .or. trim(nameOfSpecies) == "E+A")) then

      densityMatrix%values(occupationNumber, :) = densityMatrix%values(occupationNumber, :) + 0.25*densityMatrix%values(occupationNumber, :)*densityMatrix%values(occupationNumber + 1, :)

    end if

  end subroutine DensityMatrixSCFGuess_getGuess

  !>
  !! @brief Diagonaliza el hamiltoniano monoelectronico para obtener los
  !!                         orbitales iniciales de partida
  subroutine DensityMatrixSCFGuess_hcore(speciesID, hcore, transformation, eigenVectors)
    implicit none
    integer, intent(in) :: speciesID
    type(Matrix), intent(in) :: hcore
    type(Matrix), intent(in) :: transformation
    type(Matrix), intent(inout) :: eigenVectors

    type(Matrix) :: hcoreTransformed
    type(Vector) :: eigenValues

    integer(8) :: orderOfMatrix

    orderOfMatrix = size(hcore%values, DIM=1)

    if (.not. allocated(eigenVectors%values)) then
      call Matrix_constructor(eigenVectors, orderOfMatrix, orderOfMatrix, 0.0_8)
    end if

    call Matrix_constructor(hcoreTransformed, orderOfMatrix, orderOfMatrix, 0.0_8)
    call Vector_constructor(eigenValues, orderOfMatrix, 0.0_8)

    hcoreTransformed%values = matmul(matmul(transpose(transformation%values), hcore%values), transformation%values)

!    call Matrix_eigen(hcoreTransformed, eigenValues, eigenVectors, SYMMETRIC)
    call Matrix_eigen_dsyevr(hcoreTransformed, eigenValues, 1_4, int(orderofMatrix,4), eigenVectors, SYMMETRIC)

    eigenVectors%values = matmul(transformation%values, eigenVectors%values)

    call Matrix_destructor(hcoreTransformed)
    call Vector_destructor(eigenValues)

  end subroutine DensityMatrixSCFGuess_hcore

  !>
  !! @brief  Maneja excepciones de la clase
  subroutine DensityMatrixSCFGuess_exception(typeMessage, description, debugDescription)
    implicit none

    integer :: typeMessage
    character(*) :: description
    character(*) :: debugDescription

    type(Exception) :: ex

    call Exception_constructor(ex, typeMessage)
    call Exception_setDebugDescription(ex, debugDescription)
    call Exception_setDescription(ex, description)
    call Exception_show(ex)
    call Exception_destructor(ex)

  end subroutine DensityMatrixSCFGuess_exception

end module DensityMatrixSCFGuess_

!>
  !! @brief Realiza un calculo Huckel extendido utilizando la base
  !!                 MINI de Huzinaga, proyectando esta sobre la base que se
  !!                 este utilizando
! subroutine DensityMatrixSCFGuess_huckel( densityMatrix, speciesID )
!   implicit none
!   type(Matrix), intent(inout) :: densityMatrix
!   integer, intent(in) :: speciesID

! integer :: ocupationNumber
! integer(8) :: orderOfMatrix
! integer :: i

! ocupationNumber = MolecularSystem_getOcupationNumber( speciesID )
! orderOfMatrix = MolecularSystem_getTotalnumberOfContractions( speciesID )

! if ( .not.allocated(densityMatrix%values) ) then

!    call Matrix_constructor(  densityMatrix , orderOfMatrix, orderOfMatrix, 0.0_8 )

! else

!    densityMatrix%values=0.0_8

! end if

! do i=1, ocupationNumber

!    densityMatrix%values(i,i) =1.0_8

! end do

! end subroutine DensityMatrixSCFGuess_huckel

!>
  !! @brief Retorna una matriz con unos en la diagonal, hasta el numero
  !!                         de ocupacion
! subroutine DensityMatrixSCFGuess_ones( densityMatrix, speciesID )
!   implicit none

!   type(Matrix), intent(inout) :: densityMatrix
!   integer, intent(in) :: speciesID

!   integer :: ocupationNumber
!   integer(8) :: orderOfMatrix
!   integer :: i

!   ocupationNumber = MolecularSystem_getOcupationNumber( speciesID )
!   orderOfMatrix = MolecularSystem_getTotalnumberOfContractions( speciesID )

!   if ( .not.allocated(densityMatrix%values) ) then

!      call Matrix_constructor(  densityMatrix , orderOfMatrix, orderOfMatrix, 0.0_8 )

!   else

!      densityMatrix%values=0.0_8

!   end if

!   do i=1, ocupationNumber

!      densityMatrix%values(i,i) =1.0_8

!   end do

! end subroutine DensityMatrixSCFGuess_ones

!>
  !! @brief Genera la matriz de densidad incial a partir de los coeficientes de una especie dada
! subroutine DensityMatrixSCFGuess_read( densityMatrix, speciesID, binnary )
!   implicit none

!   type(Matrix), intent(inout) :: densityMatrix
!   integer, intent(in) :: speciesID
!   logical, intent(in) :: binnary

!   type(Matrix) :: vectors
!   character(30) :: nameOfSpecie
!   integer :: orderOfMatrix
!   integer(8) :: numberOfMatrixElements
!   integer :: ocupationNumber
!   integer :: i, j, k

!   wfnUnit = 30

!   numberOfMatrixElements = int(orderOfMatrix, 8) ** 2_8

!   ocupationNumber = molSys%species(speciesID)%ocupationNumber

!   !    vectors = Matrix_getFromFile(orderOfMatrix, orderOfMatrix, &
!   !         file=trim(CONTROL_instance%INPUT_FILE)//trim(nameOfSpecie)//".vec", binary = .false.)

!   call matrix_constructor( densitymatrix, int(orderofmatrix,8), int(orderofmatrix,8), 0.0_8 )

!   densityMatrix%values =  MolecularSystem_getEta( speciesID ) * densityMatrix%values

!   call Matrix_destructor(vectors)

! end subroutine DensityMatrixSCFGuess_read
