      subroutine vumat(
C Read only -
     1  nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2  stepTime, totalTime, dt, cmname, coordMp, charLength,
     3  props, density, strainInc, relSpinInc,
     4  tempOld, stretchOld, defgradOld, fieldOld,
     3  stressOld, stateOld, enerInternOld, enerInelasOld,
     6  tempNew, stretchNew, defgradNew, fieldNew,
C Write only -
     5  stressNew, stateNew, enerInternNew, enerInelasNew )
C
      include 'vaba_param.inc'


      dimension props(nprops), density(nblock),

     1  coordMp(nblock,*),
     2  charLength(*), strainInc(nblock,ndir+nshr),
     3  relSpinInc(*), tempOld(*),
     4  stretchOld(*), defgradOld(*),
     5  fieldOld(*), stressOld(nblock,ndir+nshr),
     6  stateOld(nblock,nstatev), enerInternOld(nblock),
     7  enerInelasOld(nblock), tempNew(*),
     8  stretchNew(*), defgradNew(*), fieldNew(*),
     9  stressNew(nblock,ndir+nshr), stateNew(nblock,nstatev),
     1  enerInternNew(nblock), enerInelasNew(nblock),
     2  ustran(2),ustress(2),udstran(2),uddsdde(2,2)
C
      character*80 cmname
    
       if (cmname(5:5) .eq.'2')then
       call VUMAT_Shell(
C Read only -
     1  nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2  stepTime, totalTime, dt, cmname, coordMp, charLength,
     3  props, density, strainInc, relSpinInc,
     4  tempOld, stretchOld, defgradOld, fieldOld,
     3  stressOld, stateOld, enerInternOld, enerInelasOld,
     6  tempNew, stretchNew, defgradNew, fieldNew,
C Write only -
     5  stressNew, stateNew, enerInternNew, enerInelasNew )
        else if (cmname(5:5).eq.'1') then
                 call VUMAT_beam(
C Read only -
     1  nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2  stepTime, totalTime, dt, cmname, coordMp, charLength,
     3  props, density, strainInc, relSpinInc,
     4  tempOld, stretchOld, defgradOld, fieldOld,
     3  stressOld, stateOld, enerInternOld, enerInelasOld,
     6  tempNew, stretchNew, defgradNew, fieldNew,
C Write only -
     5  stressNew, stateNew, enerInternNew, enerInelasNew )
        end if
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      RETURN
       END

      subroutine vumat_Shell(
     1  nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2  stepTime, totalTime, dt, cmname, coordMp, charLength,
     3  props, density, strainInc, relSpinInc,
     4  tempOld, stretchOld, defgradOld, fieldOld,
     3  stressOld, stateOld, enerInternOld, enerInelasOld,
     6  tempNew, stretchNew, defgradNew, fieldNew,
     5  stressNew, stateNew, enerInternNew, enerInelasNew )
C
      include 'vaba_param.inc'
C
C Elastic predictor, radial corrector algorithm.
C
      dimension props(nprops), density(nblock),
     1  coordMp(nblock,*),
     2  charLength(*), strainInc(nblock,ndir+nshr),
     3  relSpinInc(*), tempOld(*),
     4  stretchOld(*), defgradOld(*),
     5  fieldOld(*), stressOld(nblock,ndir+nshr),
     6  stateOld(nblock,nstatev), enerInternOld(nblock),
     7  enerInelasOld(nblock), tempNew(*),
     8  stretchNew(*), defgradNew(*), fieldNew(*),
     9  stressNew(nblock,ndir+nshr), stateNew(nblock,nstatev),
     1  enerInternNew(nblock), enerInelasNew(nblock)

C  Define additional arraies besides those in the Abaqus  
    
      dimension EFF_STRESS_VECTOR(ndir),
	1  EFF_STRESS_TENSOR(ndir-1,ndir-1),EFF_STRESS_VECTOR_POS(ndir),
	1  EFF_STRESS_VECTOR_NEG(ndir),
	1  PS(ndir-1,ndir-1),AN(ndir-1,ndir-1),STRESS_VECTOR_NEW(ndir),
	1  EDSTRAN(ndir),UNIT_EFF_STRESS_TENSOR(ndir-1,ndir-1),
	1  UNIT_EFF_STRESS_VECTOR(ndir),
	1  EFF_STRESS_TENSOR_POS(ndir-1,ndir-1),
	1  EFF_STRESS_TENSOR_NEG(ndir-1,ndir-1),
	1  DDSDDE(ndir,ndir)
C
      character*80 cmname
C
      parameter( zero=0., one =1., two=2., three=3.,
     1  third=one/three, half =.5, twoThirds =two/three,
     2  threeHalfs=1.5, EN=1000,UT=2.1*10**9,US=6*10**10)
C---------------------------------------------------------------------------------C
C     totally there are ndir+nshr+6 state variables in the model
C---------------------------------------------------------------------------------C
C     stateOld/new(1-ndir+nshr) -------effective stress											 
C     stateOld/new(ndir+nshr+1) -------THRESHOLD_TENSILE, tensile damage thershold											 
C	stateOld/new(ndir+nshr+2) -------THRESHOLD_SHEAR, shear damage thershold 
C	stateOld/new(ndir+nshr+3) -------DAMAGE_TENSILE, tensile damage variable 				 
C	stateOld/new(ndir+nshr+4) -------DAMAGE_SHEAR, shear damage variable		 
C	stateOld/new(ndir+nshr+5) -------DEER_TENSILE, tensile damage energy release rate										 
C	stateOld/new(ndir+nshr+6) -------DEER_SHEAR, shear damage energy release rate
C---------------------------------------------------------------------------------C
C     totally there are 9 material constants in the model
C---------------------------------------------------------------------------------C
C     PROPS(1) ------- E, Elastic modulus											 
C     PROPS(2) ------- NU, Possion rate											 
C	PROPS(3) ------- The rate of equi-biaxial compressive strehgth to 
C                       axial compressive strehgth 
C	PROPS(4) ------- FT_ELASTIC, The linear elastic tensile limit				 
C	PROPS(5) ------- FC_ELASTIC, The linear elastic compressive limit		 
C	PROPS(6) ------- AT, tensile damage parameter										 
C	PROPS(7) ------- AS, shear damage parameter A minus					 
C	PROPS(8) ------- BS, shear damage parameter B minus					 
C	PROPS(9) ------- PLASTIC_FACTOR, The plastic factor 
C --------------------------------------------------------------------------------C 																				 C
C							Elastic properties									 																				 C
C --------------------------------------------------------------------------------C 						      
C     EMOD, Elastic modulus	
      EMOD     = props(1)
      ENU=PROPS(2)
      IF((ENU .GT. 0.4999) .AND. (ENU .LT. 0.5001)) ENU=0.499
      EG2=EMOD/(ONE+ENU)
      EG=EG2/TWO
C -------------------------------------------------------------------------------- C
C -------------------------------------------------------------------------------- C
C																				 C
C					STRENGTHENING PARAMETERS ALPHA AND BETA						 C
C																				 C
C -------------------------------------------------------------------------------- C
	RATIO=PROPS(3)
	ALPHA=(RATIO-ONE)/(TWO*RATIO-ONE)
C -------------------------------------------------------------------------------- C
C																				 C
C					DAMAGE THRESHOLDS: THRESHOLD_TENSILE0, THRESHOLD_SHEAR0						 C
C																				 C
C -------------------------------------------------------------------------------- C
	FT_ELASTIC=ZERO
	THRESHOLD_TENSILE0=FT_ELASTIC
C -------------------------------------------------------------------------------- C
	FC_ELASTIC=ZERO
	THRESHOLD_SHEAR0=(ONE-ALPHA)*FC_ELASTIC
C -------------------------------------------------------------------------------- C
C																				 C
C					PARAMETERS IN THE TENSILE DAMAGE SCALAR						 C
C																				 C
C -------------------------------------------------------------------------------- C
      STRH_T=props(4)
      EPS_T=props(5)
      ALPHA_T=props(6)
C -------------------------------------------------------------------------------- C
C																				 C
C					 PARAMETERS IN THE SHEAR DAMAGE SCALAR						 C
C																				 C
C -------------------------------------------------------------------------------- C
      STRH_C=props(7)
      EPS_C=props(8)
      ALPHA_C=props(9)
C -------------------------------------------------------------------------------- C
C																				 C
C					   			  PLASTIC FACTOR								 C
C																				 Cg
C -------------------------------------------------------------------------------- C
	PLASTIC_FACTOR=PROPS(10)
C -------------------------------------------------------------------------------- C
	DDSDDE=0
	DO 20 K1=1,ndir-1
		DO 10 K2=K1+1,ndir-1
			DDSDDE(K2,K1)=ENU*EMOD/(ONE-ENU*ENU)
			DDSDDE(K1,K2)=ENU*EMOD/(ONE-ENU*ENU)
10		ENDDO
		DDSDDE(K1,K1)=EMOD/(ONE-ENU*ENU)
20    ENDDO
		DDSDDE(ndir,ndir)=EG
C -------------------------------------------------------------------------------- C																				 C
C					   			  VISCOUS DAMAGE PARAMETERS						 C																				 C
C -------------------------------------------------------------------------------- C
C
C -------------------------------------------------------------------------------- C
C Trial stress  in vectorial form
      IF(STEPTIME.EQ.ZERO)THEN
       do i = 1,nblock
	  do j=1,ndir-1
	     EDSTRAN(j)=strainInc(i,j)
	  enddo
		EDSTRAN(ndir)=strainInc(i,4)
       EFF_STRESS_VECTOR=MATMUL(DDSDDE,EDSTRAN)
	do j=1,ndir-1
		stressNew(i,j)=stateOld(i,j)+EFF_STRESS_VECTOR(j)
	enddo
	stressNew(i,ndir+nshr)=stateOld(i,ndir)+EFF_STRESS_VECTOR(ndir)
	enddo
	else
       do i = 1,nblock
	do j=1,ndir-1
	     EDSTRAN(j)=strainInc(i,j)
	  enddo
		EDSTRAN(ndir)=strainInc(i,4)
		EFF_STRESS_VECTOR=MATMUL(DDSDDE,EDSTRAN)
	do j=1,ndir-1
	    EFF_STRESS_VECTOR(j)=EFF_STRESS_VECTOR(j)+stateOld(i,j)
	  enddo
	EFF_STRESS_VECTOR(ndir)=stateOld(i,ndir)+EFF_STRESS_VECTOR(ndir)
C -------------------------------------------------------------------------------- C
C  End of update trail effectivestress in the form of vector efftristress(j)
C -------------------------------------------------------------------------------- C
C -------------------------------------------------------------------------------- C																				 C
C					TENSILE DAMAGE THRESHOLD OF PREVIOUS TIME					 C																				 C
C -------------------------------------------------------------------------------- C
	  THRESHOLD_TENSILE=stateOld(i,ndir+1)
	  THRESHOLD_TENSILE=MAX(THRESHOLD_TENSILE,THRESHOLD_TENSILE0)
C -------------------------------------------------------------------------------- C																				 C
C					 SHEAR DAMAGE THRESHOLD OF PREVIOUS TIME					 C																				 C
C -------------------------------------------------------------------------------- C
	  THRESHOLD_SHEAR=stateOld(i,ndir+2)
	  THRESHOLD_SHEAR=MAX(THRESHOLD_SHEAR,THRESHOLD_SHEAR0)
C -------------------------------------------------------------------------------- C																				 C
C					 TENSILE DAMAGE SCALAR OF PREVIOUS TIME						 C																				 C
C -------------------------------------------------------------------------------- C
	  DAMAGE_TENSILE=stateOld(i,ndir+3)
C -------------------------------------------------------------------------------- C																				 C
C					  SHEAR DAMAGE SCALAR OF PREVIOUS TIME						 C																				 C
C -------------------------------------------------------------------------------- C
	  DAMAGE_SHEAR=stateOld(i,ndir+4)
C -------------------------------------------------------------------------------- C																				 C
C					 TENSILE DAMAGE ENERGY RELEASE RATE OF PREVIOUS TIME						 C																				 C
C -------------------------------------------------------------------------------- C
C	  DEER_TENSILE=stateOld(i,ndir+nshr+5)
C -------------------------------------------------------------------------------- C																				 C
C					  SHEAR DAMAGE ENERGY RELEASE RATE OF PREVIOUS TIME			 C																				 C
C -------------------------------------------------------------------------------- C
C	  DEER_SHEAR=stateOld(i,ndir+nshr+6)
C -------------------------------------------------------------------------------- C																				 C
C			The modified factor of elastic effective stress is set to 1.0        C																				 C
C -------------------------------------------------------------------------------- C
	  FACTOR_MOD=ONE
C -------------------------------------------------------------------------------- C
C  transform the trail effectivestress in the form of tensor 
C -------------------------------------------------------------------------------- C
        CALL SVTM(EFF_STRESS_VECTOR,EFF_STRESS_TENSOR,ndir-1)
C -------------------------------------------------------------------------------- C																				 C
C			SPLIT THE TRIAL EFFECTIVE STRESS TENSOR INTO TENSILE AND			 C 
C							 COMPRESSIVE COMPONENTS								 C																				 C
C -------------------------------------------------------------------------------- C
	  CALL SPLIT(EFF_STRESS_TENSOR,EFF_STRESS_TENSOR_POS,
	1		   EFF_STRESS_TENSOR_NEG,ndir-1,PS,AN)
C -------------------------------------------------------------------------------- C
C		CALCULATE EQUIVALENT TENSILE DAMAGE ENERGY RELEASE RATE(ETDERR)			 C
C -------------------------------------------------------------------------------- C	
	  CALL ETDERR(EFF_STRESS_TENSOR,EFF_STRESS_TENSOR_POS,ENU,EMOD,
	1		    ENERGY_TENSILE,ndir-1)
C -------------------------------------------------------------------------------- C
C		CALCULATE EQUIVALENT  SHEAR DAMAGE ENERGY RELEASE RATE BASED ON THE		 C 
C						  TRIAL EFFECTIVE STRSS TENSOR							 C
C -------------------------------------------------------------------------------- C
	  CALL ESDERR(EFF_STRESS_TENSOR_NEG,ALPHA,EMOD,ENERGY_SHEAR,
	1			EFF_STRESS_TRACE,EFF_STRESS_INV2,ndir-1)
C -------------------------------------------------------------------------------- C	
C		  JUDGE WHETHER THE PLASTIC FACTOR IS LARGER THAN 0.0, IF SO, THE		 C
C					COMPRESSIVE PLASTIC STRAIN IS INTRODUCED					 C
C -------------------------------------------------------------------------------- C
	  IF(PLASTIC_FACTOR.GT.ZERO) THEN
C -------------------------------------------------------------------------------- C
C		 JUDGE WHETHER THE EQUILENT SHEAR DAMAGE ENERGY RELEASE RATE AT			 C
C		  THIS TIME IS LARGER THAN THE ONE AT THE PREVIOUS TIME. IF SO,			 C
C								  DAMAGE EVOLVES								 C
C -------------------------------------------------------------------------------- C
		IF(ENERGY_SHEAR.GT.THRESHOLD_SHEAR) THEN
C -------------------------------------------------------------------------------- C
C			  CALCULATE THE LENGTH OF TRIAL EFFCTIVE STRESS TENSOR				 C
C -------------------------------------------------------------------------------- C
			CALL DOTMATMUL(EFF_STRESS_TENSOR,EFF_STRESS_TENSOR,
	1					   EFF_STRESS_LENGTH,ndir-1)
C -------------------------------------------------------------------------------- C
			EFF_STRESS_LENGTH=SQRT(EFF_STRESS_LENGTH)
C -------------------------------------------------------------------------------- C
C				CALCULATE THE UNIT TRIAL EFFCTIVE STRESS TENSOR					 C
C -------------------------------------------------------------------------------- C			
			UNIT_EFF_STRESS_TENSOR=EFF_STRESS_TENSOR/
	1							   EFF_STRESS_LENGTH
C -------------------------------------------------------------------------------- C
C			 TRANSFORM THE UNIT TRIAL EFFCTIVE STRESS TENSOR INTO				 C 
C							    STRESS VECTOR									 C
C -------------------------------------------------------------------------------- C	
			CALL SMTV(UNIT_EFF_STRESS_VECTOR,UNIT_EFF_STRESS_TENSOR,
	1				  ndir-1)
C -------------------------------------------------------------------------------- C
C			CALL CULCULATE THE DOT PRODUCT OF UNIT_EFF_STRESS_VECTOR 			 C
C						AND	THE STRAIN INCREMENT VECTOR							 C 
C -------------------------------------------------------------------------------- C
			UNIT_STRESS_DSTRAN=DOT_PRODUCT(UNIT_EFF_STRESS_VECTOR,
	1						   EDSTRAN)
C -------------------------------------------------------------------------------- C
C			JUDGE WHETHER THE UNIT_STRESS_DSTRAN IS LARGER THAN 0.0				 C
C			IF SO, THEN THE EVOLUTION OF PLASTIC STRAIN IS POSSIBLE				 C 
C -------------------------------------------------------------------------------- C
			IF(UNIT_STRESS_DSTRAN .GT. ZERO) THEN
				HEA_DDAMAGE_SHEAR=ONE
C -------------------------------------------------------------------------------- C
C		     CALCULATE THE MODIFIED FACTOR OR TRIAL EFFCTIVE STRESS TENSOR		 C
C -------------------------------------------------------------------------------- C
				CALL HEAVISIDE(UNIT_STRESS_DSTRAN,
	1						   HEA_UNIT_STRESS_DSTRAN)
C -------------------------------------------------------------------------------- C
				FACTOR_MOD=ONE-PLASTIC_FACTOR*EMOD*HEA_DDAMAGE_SHEAR*
	1					   HEA_UNIT_STRESS_DSTRAN*UNIT_STRESS_DSTRAN/
     2					   EFF_STRESS_LENGTH
C -------------------------------------------------------------------------------- C
				IF((FACTOR_MOD*ENERGY_SHEAR).LT.THRESHOLD_SHEAR)THEN 
					FACTOR_MOD=ONE
	            ENDIF
	        ENDIF
	    ENDIF
	  ENDIF
C -------------------------------------------------------------------------------- C
C		THE FOLLOWING IS TO UPDATE THE STRESS TENSOR AND TRANSFORM IT			 C 
C		INTO STRESS	VECTOR AND UPDATE THE TRIAL DAMAGE ENERGY RELEASE RATE		 C						 C
C -------------------------------------------------------------------------------- C
	  EFF_STRESS_TENSOR=FACTOR_MOD*EFF_STRESS_TENSOR
	  EFF_STRESS_TENSOR_POS=FACTOR_MOD*EFF_STRESS_TENSOR_POS
	  EFF_STRESS_TENSOR_NEG=FACTOR_MOD*EFF_STRESS_TENSOR_NEG
	  PS=FACTOR_MOD*PS
	  EFF_STRESS_TRACE=FACTOR_MOD*EFF_STRESS_TRACE
	  EFF_STRESS_INV2=FACTOR_MOD*EFF_STRESS_INV2
	  ENERGY_TENSILE=FACTOR_MOD*ENERGY_TENSILE
	  ENERGY_SHEAR=FACTOR_MOD*ENERGY_SHEAR
C -------------------------------------------------------------------------------- C
C		   TRANSFORM EFFECTIVE STRESS TENSOR TO EFFECTIVE STRESS VECTOR			 C
C -------------------------------------------------------------------------------- C
	  CALL SMTV(EFF_STRESS_VECTOR,EFF_STRESS_TENSOR,ndir-1)
	  CALL SMTV(EFF_STRESS_VECTOR_POS,EFF_STRESS_TENSOR_POS,ndir-1)
	  CALL SMTV(EFF_STRESS_VECTOR_NEG,EFF_STRESS_TENSOR_NEG,ndir-1)
C -------------------------------------------------------------------------------- C
C		   END OF EFFECTIVE STRESS AND DAMAGE ENERGY RELEASE RATE CALCULATION	 C
C -------------------------------------------------------------------------------- C
C      UPDATE TENSILE AND SHEAR DAMAGE DAMAGE_TENSILE AND DAMAGE_SHEAR             C
C -------------------------------------------------------------------------------- C
        IF(ENERGY_TENSILE.GT.THRESHOLD_TENSILE)THEN
	if(THRESHOLD_TENSILE.LE.1.0e5) then
		THRESHOLD_TENSILE=ENERGY_TENSILE
		CALL HEAVISIDE(ENERGY_TENSILE/THRESHOLD_TENSILE-1.0,
	1						   HEA_TENSILE_THRESHOLD)	          
	  THRESHOLD_TENSILE=THRESHOLD_TENSILE+dt*UT*HEA_TENSILE_THRESHOLD*
	1					   (ENERGY_TENSILE/THRESHOLD_TENSILE-1.0)**5.5
	else
	CALL HEAVISIDE(ENERGY_TENSILE/THRESHOLD_TENSILE-1.0,
	1						   HEA_TENSILE_THRESHOLD)
	  THRESHOLD_TENSILE=THRESHOLD_TENSILE+dt*UT*HEA_TENSILE_THRESHOLD*
	1					   (ENERGY_TENSILE/THRESHOLD_TENSILE-1.0)**5.5
	endif
C------------------------------------------------------------------------------------
C
C       TENSILE ENERGY EQUIVALENT STRAIN
C
C------------------------------------------------------------------------------------
          EQ_STRAIN_TENSILE=THRESHOLD_TENSILE/EMOD
C -------------------------------------------------------------------------------- C
	   CALL DMGEV(EMOD,STRH_T,EPS_T,ALPHA_T,EQ_STRAIN_TENSILE,
	1     DAMAGE_TENSILE)
	  ENDIF
C	  
        IF(ENERGY_SHEAR.GT.THRESHOLD_SHEAR)THEN
	if (THRESHOLD_SHEAR .le. 1.e5) then
	THRESHOLD_SHEAR=ENERGY_SHEAR
	CALL HEAVISIDE(ENERGY_SHEAR/THRESHOLD_SHEAR-1,
	1						   HEA_SHEAR_THRESHOLD)
	THRESHOLD_SHEAR=THRESHOLD_SHEAR+dt*US*HEA_SHEAR_THRESHOLD*
	1					   (ENERGY_SHEAR/THRESHOLD_SHEAR-1.0)**4.5
	else
	CALL HEAVISIDE(ENERGY_SHEAR/THRESHOLD_SHEAR-1,
	1						   HEA_SHEAR_THRESHOLD)
	THRESHOLD_SHEAR=THRESHOLD_SHEAR+dt*US*HEA_SHEAR_THRESHOLD*
	1					   (ENERGY_SHEAR/THRESHOLD_SHEAR-1.0)**4.5
	endif
CC------------------------------------------------------------------------------------
C
C       SHEAR ENERGY EQUIVALENT STRAIN
C
C------------------------------------------------------------------------------------
          EQ_STRAIN_SHEAR=THRESHOLD_SHEAR/EMOD/(1-ALPHA)
C		/ABS(ALPHA+SQRT(3.D0)) 
C -------------------------------------------------------------------------------- C
	CALL DMGEV(EMOD,STRH_C,EPS_C,ALPHA_C,EQ_STRAIN_SHEAR,DAMAGE_SHEAR)
	  ENDIF
C -------------------------------------------------------------------------------- C
C      UPDATE STRESS VECTOR                                                        C
C -------------------------------------------------------------------------------- C
        STRESS_VECTOR_NEW=(1-DAMAGE_TENSILE)*EFF_STRESS_VECTOR_POS+
	1                    (1-DAMAGE_SHEAR)*EFF_STRESS_VECTOR_NEG
	  do j=1,ndir-1
	    stressNew(i,j)=STRESS_VECTOR_NEW(j)
	  enddo
	stressNew(i,ndir+nshr)=STRESS_VECTOR_NEW(ndir)
C -------------------------------------------------------------------------------- C
C      UPDATE STATE VARIABLES                                                      C
C -------------------------------------------------------------------------------- C
        do j=1,ndir
	   stateNEW(i,j)=EFF_STRESS_VECTOR_POS(j)+EFF_STRESS_VECTOR_NEG(j)
	  enddo
C
      stateNEW(i,ndir+1)=THRESHOLD_TENSILE
	  stateNEW(i,ndir+2)=THRESHOLD_SHEAR
	  stateNEW(i,ndir+3)=DAMAGE_TENSILE
	  stateNEW(i,ndir+4)=DAMAGE_SHEAR
         IF(DAMAGE_SHEAR.GT.0.9995.OR.DAMAGE_TENSILE.GT.0.9995)THEN
         stateNEW(i,ndir+5)=0
        ENDIF   
C -------------------------------------------------------------------------------- C
C      END OF UPDATE                                                               C
C -------------------------------------------------------------------------------- C
      end do
	endif
	return
	end

C -------------------------------------------------------------------------------- C
C																				 C
C						SUBROUTINES WHICH ARE USED IN THE UMAT					 C
C																				 C
C -------------------------------------------------------------------------------- C
C								 SUBROUTINE SVTM							     C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SVTM(VECTOR,TENSOR,N)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
C -------------------------------------------------------------------------------- C
	DIMENSION VECTOR((N*N+N)/2),TENSOR(N,N)
	I=N+1
C -------------------------------------------------------------------------------- C
	DO K1=1,N
		TENSOR(K1,K1)=VECTOR(K1)
		DO K2=K1+1,N
			TENSOR(K1,K2)=VECTOR(I)
			TENSOR(K2,K1)=VECTOR(I)	
			I=I+1
		ENDDO
	ENDDO
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C	
C		SUBROUTINE SMTV IS TO TRANSFORM A SECOND-ORDER SYMMTRIC STRESS			 C
C					TENSOR(N,N) INTO A STRESS VECTOR(ndir+nshr)				     C 
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SMTV(VECTOR,TENSOR,N)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	DIMENSION VECTOR((N*N+N)/2),TENSOR(N,N)
	DO 450 K1=1,N
		VECTOR(K1)=TENSOR(K1,K1)
450	CONTINUE	
	VECTOR(1+N)=TENSOR(1,2)
	IF (N .EQ. 3) THEN
		VECTOR(2+N)=TENSOR(1,3)
		VECTOR(3+N)=TENSOR(2,3)
	ENDIF			
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C																			 C
C			SUBROUTINE SPLIT IS TO CALCULATE THE PRINCIPAL VALUES AND			 C
C		   DIRECTIONS OF THE EFFECTIVE STRESS TENSOR, AND SPLIT IT INTO			 C
C					   TENSILE AND COMPRESSIVE COMPONENT						 C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SPLIT(S,S_TEN,S_COM,N,PS,AN)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	DIMENSION S(N,N),S_TEN(N,N),S_COM(N,N),PS(N,N),PS_TEN(N,N),
	1 AN(N,N),HEA_PS(N)
	PARAMETER (ZERO=0.0D0,EPS=1.0D-4)
C -------------------------------------------------------------------------------- C																				 C
C		  OBTAIN THE EIGENVALUES AND CORESPONNG EIGENVECTORS OF STRESS			 C
C									TENSOR										 C																				 C
C -------------------------------------------------------------------------------- C
	PS=S
	PS_TEN=ZERO
C -------------------------------------------------------------------------------- C
	CALL SJACOBI(PS,N,AN)
C -------------------------------------------------------------------------------- C
      DO K1=1,N
		IF (PS(K1,K1) .GT. ZERO) PS_TEN(K1,K1)=PS(K1,K1)
	ENDDO
	S_TEN=MATMUL(AN,PS_TEN)
	S_TEN=MATMUL(S_TEN,TRANSPOSE(AN))
	S_COM=S-S_TEN	
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C																				 C
C		   SUBROUTINE SJACOBI IS USED TO CALCULATE THE EIGENVALUES AND			 C
C			  THE CORRESPONGDING EIGENVECTORS OF A SYMMETRIC MATRIX				 C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SJACOBI(A,N,V)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	DIMENSION A(N,N),V(N,N)
	PARAMETER (ZERO=0.0D0,ONE=1.0D0,TWO=2.0D0)
	INTEGER P,Q
	EPS=1.0d-9
	L=1
	DO 610 I=1,N
	  V(I,I)=ONE
	  DO 600 J=1,N
	    IF (I .NE. J) V(I,J)=ZERO
600	  CONTINUE
610	CONTINUE
620	FM=ZERO
	DO 640 I=2,N
		DO 630 J=1,I-1
			IF (ABS(A(I,J)).GT.FM) THEN
				FM=ABS(A(I,J))
				P=I
				Q=J
			END IF
630		CONTINUE
640	CONTINUE
	IF (FM .LT. EPS) THEN
	  L=1
	  RETURN
	END IF
	IF (L .GT. 100) THEN
	  L=0
	  RETURN
	END IF
	L=L+1
	X=-A(P,Q)
	Y=(A(Q,Q)-A(P,P))/TWO
	OMEGA=X/SQRT(X*X+Y*Y)
	IF (Y.LT.ZERO) OMEGA=-OMEGA
	SN=ONE+SQRT(ONE-OMEGA*OMEGA)
	SN=OMEGA/SQRT(TWO*SN)
	CN=SQRT(ONE-SN*SN)
	FM=A(P,P)
	A(P,P)=FM*CN*CN+A(Q,Q)*SN*SN+A(P,Q)*OMEGA
	A(Q,Q)=FM*SN*SN+A(Q,Q)*CN*CN-A(P,Q)*OMEGA
	A(P,Q)=ZERO
	A(Q,P)=ZERO
	DO 650 J=1,N
	  IF ((J.NE.P).AND.(J.NE.Q)) THEN
	    FM=A(P,J)
	    A(P,J)=FM*CN+A(Q,J)*SN
	    A(Q,J)=-FM*SN+A(Q,J)*CN
	  END IF
650	CONTINUE
	DO 660 I=1,N
	  IF ((I.NE.P).AND.(I.NE.Q)) THEN
	    FM=A(I,P)
	    A(I,P)=FM*CN+A(I,Q)*SN
	    A(I,Q)=-FM*SN+A(I,Q)*CN
	  END IF
660	CONTINUE
	DO 670 I=1,N
	  FM=V(I,P)
	  V(I,P)=FM*CN+V(I,Q)*SN
	  V(I,Q)=-FM*SN+V(I,Q)*CN
670	CONTINUE
	GOTO 620
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C	
C			 SUBROUTINE ETDERR TO CALCULATE EQUILENT TENSILE DAMAGE				 C
C						  ENERGY RELEASE RATE(EDERR)							 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE ETDERR(S,S1,xnu,e,Y,N)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	DIMENSION S(N,N),S1(N,N)
	PARAMETER (ZERO=0.0D0,ONE=1.0D0,TWO=2.0D0)
	TRACE=ZERO
	TRACE1=ZERO
	DO 800 K1=1,N
		TRACE=TRACE+S(K1,K1)
		TRACE1=TRACE1+S1(K1,K1)
800	CONTINUE
	CALL DOTMATMUL(S1,S1,Y,N)
	Y=(ONE+xnu)*Y-xnu*TRACE*TRACE1
	Y=SQRT(Y)
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C	
C			  SUBROUTINE ESDERR TO CALCULATE EQUILENT SHEAR DAMAGE				 C
C						   ENERGY RELEASE RATE(EDERR)							 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE ESDERR(A,ALPHA,e,Y,A_TRACE,A_INV2,N)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	DIMENSION A(N,N)
	PARAMETER (ZERO=0.0D0,TWO=2.0D0,THREE=3.0D0)
	A_TRACE=ZERO
	DO 850 K1=1,N
		A_TRACE=A_TRACE+A(K1,K1)
850	CONTINUE
      IF((A(1,1).EQ.A(2,2)).AND.(A(2,2).EQ.A(3,3)))THEN
        A_INV2=0.0
	ELSE
	  CALL DOTMATMUL(A,A,A_INV2,N)
	  A_INV2=ABS(A_INV2-A_TRACE*A_TRACE/THREE)
	  A_INV2=SQRT(THREE/TWO*A_INV2)
	ENDIF
	Y=ALPHA*A_TRACE+A_INV2
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C		 SUBROUTINE DOTMATMUL IS TO CALCUALTE THE DOT PRODUCT OF TWO			 C 
C				SECOND-ORDER TENSOR, THE RESULT IS A SCALAR						 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE DOTMATMUL(A,B,C,N)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	PARAMETER (ZERO=0.0D0)
	DIMENSION A(N,N),B(N,N)
	C=ZERO
	DO 760 K1=1,N
		DO 750 K2=1,N
			C=C+A(K1,K2)*B(K1,K2)
750		CONTINUE
760	CONTINUE
	RETURN
	END
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C
C								 SUBROUTINE HEAVISIDE							 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE HEAVISIDE(X,Y)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	PARAMETER (ZERO=0.0D0,ONE=1.0D0)
	IF(X .GT. ZERO) Y=ONE
	IF(X .LE. ZERO) Y=ZERO
	RETURN
	END
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C
C								 SUBROUTINE EENERGYTHERSHOLD					     C
C -------------------------------------------------------------------------------- C
	SUBROUTINE EENERGYTHERSHOLD(THRESHOLD,ALPHAMID,EXPONENT,FLUIDTY,
	1	       dt,THRESHOLD0,ENERGY_THRESHOLD,ENERGY_ALPHA,EN)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	REAL EEREREXPONT,UPPERIT,LOWERIT
	EK=0
      RELATIVETOLERENCE=1.0
      ENERGY_THRESHOLD=THRESHOLD
	TOLER=1.0D-3
	DO WHILE((EK.LE.EN).AND.(RELATIVETOLERENCE.GT.TOLER))
	   EEREREXPONT=ENERGY_ALPHA/((1-ALPHAMID)*THRESHOLD+
	1               ALPHAMID*ENERGY_THRESHOLD)-1
C
	   UPPERIT=THRESHOLD-ENERGY_THRESHOLD+dt*FLUIDTY*
	1        THRESHOLD0*(EEREREXPONT**EXPONENT)
C
	   LOWERIT=-1.0*(((EEREREXPONT+1)/((1-ALPHAMID)*THRESHOLD+
	1   ALPHAMID*ENERGY_THRESHOLD))*EEREREXPONT**(EXPONENT-1)
     1   *ALPHAMID*EXPONENT*dt*FLUIDTY*THRESHOLD0)-1.0
C
	   ENERGY_TENSILEIT=ENERGY_THRESHOLD-(UPPERIT/LOWERIT)
C
	   RELATIVETOLERENCE=ABS(ENERGY_TENSILEIT-ENERGY_THRESHOLD)/
	1                     ENERGY_TENSILEIT
	   ENERGY_THRESHOLD=ENERGY_TENSILEIT
	   EK=EK+1
	ENDDO
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C	
C			  SUBROUTINE DMGEV TO CALCULATE UNIAXIAL TENSILE DAMAGE	EVOLUTION			 C
C						   														 C
C																				 C
C -------------------------------------------------------------------------------- C
C -------------------------------------------------------------------------------- C
	SUBROUTINE DMGEV(EC,FCT,ECT,AD,EPS,DCT)
C -------------------------------------------------------------------------------- C
	include 'vaba_param.inc'
C -------------------------------------------------------------------------------- C
	XX=EPS/ECT
	IF (XX.LE.0) THEN
	  DCT=0.
	ELSE
	  PT=FCT/EC/ECT
	  AA=1./PT
	  IF (XX.LT.1.) THEN
          TN=EC*ECT/(EC*ECT-FCT)
          DCT=1.-PT*TN/(TN-1.+XX**TN)
	  ELSE
	    DCT=1.-PT/(AD*(XX-1.)*(XX-1.)+XX)
	  ENDIF
	ENDIF
	END SUBROUTINE
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C
C								 SUBROUTINE vumat_beam					     C
C -------------------------------------------------------------------------------- C
	 subroutine vumat_beam(
     1  nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal,
     2  stepTime, totalTime, dt, cmname, coordMp, charLength,
     3  props, density, strainInc, relSpinInc,
     4  tempOld, stretchOld, defgradOld, fieldOld,
     3  stressOld, stateOld, enerInternOld, enerInelasOld,
     6  tempNew, stretchNew, defgradNew, fieldNew,
     5  stressNew, stateNew, enerInternNew, enerInelasNew )
C
      include 'vaba_param.inc'
C
C Elastic predictor, radial corrector algorithm.
C
      dimension props(nprops), density(nblock),
     1  coordMp(nblock,*),
     2  charLength(*), strainInc(nblock,ndir+nshr),
     3  relSpinInc(*), tempOld(*),
     4  stretchOld(*), defgradOld(*),
     5  fieldOld(*), stressOld(nblock,ndir+nshr),
     6  stateOld(nblock,nstatev), enerInternOld(nblock),
     7  enerInelasOld(nblock), tempNew(*),
     8  stretchNew(*), defgradNew(*), fieldNew(*),
     9  stressNew(nblock,ndir+nshr), stateNew(nblock,nstatev),
     1  enerInternNew(nblock), enerInelasNew(nblock)

      character*80 cmname
C
      parameter( zero=0., one =1., two=2., three=3.,
     1  third=one/three, half =.5, twoThirds =two/three,
     2  threeHalfs=1.5,  EN=1000,UT=2.1*10**9,US=6*10**10)
C---------------------------------------------------------------------------------C
C     totally there are ndir+nshr+6 state variables in the model
C---------------------------------------------------------------------------------C
C     stateOld/new(1-ndir+nshr) -------effective stress											 
C     stateOld/new(ndir+nshr+1) -------THRESHOLD_TENSILE, tensile damage thershold											 
C	stateOld/new(ndir+nshr+2) -------THRESHOLD_SHEAR, shear damage thershold 
C	stateOld/new(ndir+nshr+3) -------DAMAGE_TENSILE, tensile damage variable 				 
C	stateOld/new(ndir+nshr+4) -------DAMAGE_SHEAR, shear damage variable		 
C	stateOld/new(ndir+nshr+5) -------DEER_TENSILE, tensile damage energy release rate										 
C	stateOld/new(ndir+nshr+6) -------DEER_SHEAR, shear damage energy release rate
C---------------------------------------------------------------------------------C
C     totally there are 9 material constants in the model
C---------------------------------------------------------------------------------C
C     PROPS(1) ------- E, Elastic modulus											 
C     PROPS(2) ------- NU, Possion rate											 
C	PROPS(3) ------- The rate of equi-biaxial compressive strehgth to 
C                       axial compressive strehgth 
C	PROPS(4) ------- FT_ELASTIC, The linear elastic tensile limit				 
C	PROPS(5) ------- FC_ELASTIC, The linear elastic compressive limit		 
C	PROPS(6) ------- AT, tensile damage parameter										 
C	PROPS(7) ------- AS, shear damage parameter A minus					 
C	PROPS(8) ------- BS, shear damage parameter B minus					 
C	PROPS(9) ------- PLASTIC_FACTOR, The plastic factor 
C --------------------------------------------------------------------------------C 																				 C
C							Elastic properties									 																				 C
C --------------------------------------------------------------------------------C 						      
      EMOD     = props(1)
      ENU=PROPS(2)
      IF((ENU .GT. 0.4999) .AND. (ENU .LT. 0.5001)) ENU=0.499
      EG2=EMOD/(ONE+ENU)
      EG=EG2/TWO
C -------------------------------------------------------------------------------- C
C -------------------------------------------------------------------------------- C
C																				 C
C					STRENGTHENING PARAMETERS ALPHA AND BETA						 C
C																				 C
C -------------------------------------------------------------------------------- C
	RATIO=PROPS(3)
	ALPHA=(RATIO-ONE)/(TWO*RATIO-ONE)
C -------------------------------------------------------------------------------- C
C																				 C
C					DAMAGE THRESHOLDS: THRESHOLD_TENSILE0, THRESHOLD_SHEAR0						 C
C																				 C
C -------------------------------------------------------------------------------- C
	FT_ELASTIC=ZERO
	THRESHOLD_TENSILE0=FT_ELASTIC
C -------------------------------------------------------------------------------- C
	FC_ELASTIC=ZERO
	THRESHOLD_SHEAR0=(ONE-ALPHA)*FC_ELASTIC
C -------------------------------------------------------------------------------- C
C																				 C
C					PARAMETERS IN THE TENSILE DAMAGE SCALAR						 C
C																				 C
C -------------------------------------------------------------------------------- C
      STRH_T=props(4)
      EPS_T=props(5)
      ALPHA_T=props(6)
C -------------------------------------------------------------------------------- C
C																				 C
C					 PARAMETERS IN THE SHEAR DAMAGE SCALAR						 C
C																				 C
C -------------------------------------------------------------------------------- C
      STRH_C=props(7)
      EPS_C=props(8)
      ALPHA_C=props(9)
C -------------------------------------------------------------------------------- C
C																				 C
C					   			  PLASTIC FACTOR								 C
C																				 Cg
C -------------------------------------------------------------------------------- C
	PLASTIC_FACTOR=PROPS(10)
C -------------------------------------------------------------------------------- C	
	IF(STEPTIME.EQ.ZERO)THEN
       do i = 1,nblock
       do j=1,ndir+nshr
	     stressNew(i,j)=EMOD*strainInc(i,j)
	     enddo
	     enddo
	else
	do i = 1,nblock
	EFF_STRESS=stateOld(i,1)+EMOD*strainInc(i,1)
C -------------------------------------------------------------------------------- C																				 C
C					TENSILE DAMAGE THRESHOLD OF PREVIOUS TIME					 C																				 C
C -------------------------------------------------------------------------------- C
	  THRESHOLD_TENSILE=stateOld(i,2)
	  THRESHOLD_TENSILE=MAX(THRESHOLD_TENSILE,THRESHOLD_TENSILE0)
C -------------------------------------------------------------------------------- C																				 C
C					 SHEAR DAMAGE THRESHOLD OF PREVIOUS TIME					 C																				 C
C -------------------------------------------------------------------------------- C
	  THRESHOLD_SHEAR=stateOld(i,3)
	  THRESHOLD_SHEAR=MAX(THRESHOLD_SHEAR,THRESHOLD_SHEAR0)
C -------------------------------------------------------------------------------- C																				 C
C					 TENSILE DAMAGE SCALAR OF PREVIOUS TIME						 C																				 C
C -------------------------------------------------------------------------------- C
	  DAMAGE_TENSILE=stateOld(i,4)
C -------------------------------------------------------------------------------- C																				 C
C					  SHEAR DAMAGE SCALAR OF PREVIOUS TIME						 C																				 C
C -------------------------------------------------------------------------------- C
	  DAMAGE_SHEAR=stateOld(i,5)						                   
C ------------------------------------------------------------------------  C
C		CALCULATE EQUIVALENT TENSILE DAMAGE ENERGY RELEASE RATE(ETDERR)			 C
C -------------------------------------------------------------------------------- C
	IF(EFF_STRESS.GT.ZERO.OR.EFF_STRESS.EQ.ZERO) THEN
	EFF_STRESS_POS=EFF_STRESS
		  CALL ETDERR(EFF_STRESS,EFF_STRESS_POS,ENU,EMOD,
	1		    ENERGY_TENSILE,1)
	ELSE
	EFF_STRESS_NEG=EFF_STRESS
	CALL ESDERR(EFF_STRESS_NEG,ALPHA,EMOD,ENERGY_SHEAR,
	1			EFF_STRESS_TRACE,EFF_STRESS_INV2,1)
	IF(ENERGY_SHEAR.GT.THRESHOLD_SHEAR) THEN
	EFF_STRESS_NEG=EFF_STRESS_NEG-PLASTIC_FACTOR*EMOD*strainInc(i,1)
	CALL ESDERR(EFF_STRESS_NEG,ALPHA,EMOD,ENERGY_SHEAR,
	1			EFF_STRESS_TRACE,EFF_STRESS_INV2,1)
	ENDIF
	ENDIF
	
	
	
C -------------------------------------------------------------------------------- C
C      UPDATE TENSILE AND SHEAR DAMAGE DAMAGE_TENSILE AND DAMAGE_SHEAR             C
C -------------------------------------------------------------------------------- C
        IF(ENERGY_TENSILE.GT.THRESHOLD_TENSILE)THEN
        if(THRESHOLD_TENSILE.LE.1.0e5) then
		THRESHOLD_TENSILE=ENERGY_TENSILE
		CALL HEAVISIDE(ENERGY_TENSILE/THRESHOLD_TENSILE-1.0,
	1						   HEA_TENSILE_THRESHOLD)	          
	  THRESHOLD_TENSILE=THRESHOLD_TENSILE+dt*UT*HEA_TENSILE_THRESHOLD*
	1					   (ENERGY_TENSILE/THRESHOLD_TENSILE-1.0)**5.5
	else
	CALL HEAVISIDE(ENERGY_TENSILE/THRESHOLD_TENSILE-1.0,
	1						   HEA_TENSILE_THRESHOLD)
	  THRESHOLD_TENSILE=THRESHOLD_TENSILE+dt*UT*HEA_TENSILE_THRESHOLD*
	1					   (ENERGY_TENSILE/THRESHOLD_TENSILE-1.0)**5.5
	endif
C------------------------------------------------------------------------------------
          EQ_STRAIN_TENSILE=THRESHOLD_TENSILE/EMOD
C -------------------------------------------------------------------------------- C
	   CALL DMGEV(EMOD,STRH_T,EPS_T,ALPHA_T,EQ_STRAIN_TENSILE,
	1     DAMAGE_TENSILE)	
	  ENDIF
C	  
        IF(ENERGY_SHEAR.GT.THRESHOLD_SHEAR)THEN
       if (THRESHOLD_SHEAR .le. 1.e5) then
	THRESHOLD_SHEAR=ENERGY_SHEAR
	CALL HEAVISIDE(ENERGY_SHEAR/THRESHOLD_SHEAR-1,
	1						   HEA_SHEAR_THRESHOLD)
	THRESHOLD_SHEAR=THRESHOLD_SHEAR+dt*US*HEA_SHEAR_THRESHOLD*
	1					   (ENERGY_SHEAR/THRESHOLD_SHEAR-1.0)**4.5
	else
	CALL HEAVISIDE(ENERGY_SHEAR/THRESHOLD_SHEAR-1,
	1						   HEA_SHEAR_THRESHOLD)
	THRESHOLD_SHEAR=THRESHOLD_SHEAR+dt*US*HEA_SHEAR_THRESHOLD*
	1					   (ENERGY_SHEAR/THRESHOLD_SHEAR-1.0)**4.5
	endif
C------------------------------------------------------------------------------------
          EQ_STRAIN_SHEAR=THRESHOLD_SHEAR/EMOD/(1-ALPHA)
C		/ABS(ALPHA+SQRT(3.D0)) 
C -------------------------------------------------------------------------------- C
	CALL DMGEV(EMOD,STRH_C,EPS_C,ALPHA_C,EQ_STRAIN_SHEAR,DAMAGE_SHEAR)
	  ENDIF
C -------------------------------------------------------------------------------- C
C		 JUDGE WHETHER THE EQUILENT SHEAR DAMAGE ENERGY RELEASE RATE AT			 C
C		  THIS TIME IS LARGER THAN THE ONE AT THE PREVIOUS TIME. IF SO,			 C
C								  DAMAGE EVOLVES								 C
C -------------------------------------------------------------------------------- C
	
C -----------------------------------------rint--------------------------------------- C
C      UPDATE STRESS VECTOR                                                        C
C -------------------------------------------------------------------------------- C
       IF(EFF_STRESS.GT.ZERO)THEN
       stressNew(i,1)=(1-DAMAGE_TENSILE)*EFF_STRESS_POS
       ELSE
	 stressNew(i,1)=(1-DAMAGE_SHEAR)*EFF_STRESS_NEG
	 ENDIF
	   do j=2,ndir+nshr
	     stressNew(i,j)=0
	     enddo
	 
C -------------------------------------------------------------------------------- C
C      UPDATE STATE VARIABLES                                                      C
C -------------------------------------------------------------------------------- C
C
        IF(EFF_STRESS.GT.ZERO)THEN
        stateNEW(i,1)=EFF_STRESS_POS
        ELSE
        stateNEW(i,1)=EFF_STRESS_NEG
        ENDIF
        stateNEW(i,2)=THRESHOLD_TENSILE
	  stateNEW(i,3)=THRESHOLD_SHEAR
	  stateNEW(i,4)=DAMAGE_TENSILE
	  stateNEW(i,5)=DAMAGE_SHEAR
         IF(DAMAGE_TENSILE.GT.0.9995.OR.DAMAGE_SHEAR.GT.0.9995)THEN
       		 stateNEW(i,6)=0
         ENDIF   
C -------------------------------------------------------------------------------- C
C      END OF UPDATE                                                               C
C -------------------------------------------------------------------------------- C
      end do
      endif
	return
	end	
