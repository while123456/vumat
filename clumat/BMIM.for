C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C			UMAT FOR CONCRETE OF ISOTROPIC ELASTIC PLASTIC DAMAGE				 C
C			 CONSTITUTIVE MODEL BASED ON TENSION_SHEAR MECHANISM				 C
C							PROGRAMMED BY LUKE									 C
C								 2003/05										 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! C
C																				 C
C			THE FOLLOWING IS THE INTERFACE BETWEEN ABAQUS AND UMAT				 C
C			WARNING: CAN NOT BE CHANGED, OR IT WOULD NOT WORK!!!!!				 C
C																				 C
C !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! C
      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,KSTEP,KINC)
C -------------------------------------------------------------------------------- C
      INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3)
C !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! C
C																				 C
C			  THE ABOVE IS THE INTERFACE BETWEEN ABAQUS AND UMAT				 C
C			WARNING: CAN NOT BE CHANGED, OR IT WOULD NOT WORK!!!!!				 C
C																				 C
C !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! C
C																				 C
C						THE VARIABLES USED IN THE UMAT							 C
C																				 C
C -------------------------------------------------------------------------------- C
C																				 C
C								BASIC VARIABLES									 C
C																				 C
C -------------------------------------------------------------------------------- C
C																				 C
C	EFF_STRESS_VECTOR --------- EFFECTIVE STRESS VECTOR, VECTOR OF NTENS 		 C
C	EFF_STRESS_VECTOR_POS ----- EFFECTIVE TENSILE STRESS VECTOR, VECTOR OF		 C 
C						        NTENS											 C
C	EFF_STRESS_VECTOR_NEG ----- EFFECTIVE COMPRESSIVE STRESS VECTOR, VECTOR		 C 
C						        OF NTENS										 C
C	EFF_STRESS_TENSOR --------- EFFECTIVE STRESS TENSOR, MATRIX OF NDI*NDI		 C
C	EFF_STRESS_TENSOR_POS ----- EFFECTIVE TENSILE STRESS TENSOR, MATRIX OF		 C
C							    NDI*NDI											 C	
C	EFF_STRESS_TENSOR_NEG ----- EFFECTIVE COMPRESSIVE STESS TENSOR, MATRIX		 C 
C							    OF NDI*NDI										 C
C	COMPLIANCE_TEN ------------ TENSILE COMPLIANCE MATRIX, FOURTH-ORDER			 C
C							    TENSOR, MATRIX OF NTENS*NTENS					 C
C	COMPLIANCE_COM ------------ COMPRESSIVE COMPLIANCE MATRIX, FOURTH-ORDER		 C
C								TENSOR, MATRIX OF NTENS*NTENS					 C
C	STRESS_TENSOR ------------- SECOND-ORDER STRESS TENSOR, MATRIX OF NDI*NDI	 C
C	UNIT_TENSOR_NTENS ---------- NTENS*NTENS UNIT MATRIX(FOURTH-ORDER IDENTITY	 C
C								TENSOR)											 C
C	PS ------------------------ THE DIAGONAL ELEMENTS ARE PRINCIPAL STRESSES,	 C
C								MATRIX OF NDI*NDI								 C
C	HEA_PS -------------------- THE HEAVISIDE FUNCTION OF THE PRINCIPAL			 C 
C								STRESSES, VECTOR OF NDI							 C
C	AN ------------------------ PRINCIPAL DIRECTIONS OF THE PRINCIPAL STRESSES,	 C 
C								MATRIX OF NDI*NDI								 C
C	EFF_STRESS_STRESS_TENSOR -- THE CROSS PRODUCT OF EFFECTIVE STRESS TENSOR,	 C 
C								FOURTH-ORDER TENSOR, MATRIX OF NTENS*NTENS	 	 C
C	UNIT_EFF_STRESS_TENSOR ---- UNIT EFFECTIVE STRESS TENSOR, MATRIX OF	NDI*NDI  C 
C	UNIT_EFF_STRESS_VECTOR ---- VECTOR TRANSFORMED FROM UNIT_EFF_STRESS_TENSOR,	 C
C								VECTOR OF NTENS									 C
C	DDSDDE_EP ----------------- EFFECTIVE ELASTOPLASTIC JACOBI MATRIX, MATRIX	 C 
C								OF NTENS*NTENS									 C
C																				 C
C -------------------------------------------------------------------------------- C
C																				 C
C						OTHER VARIVBLES USED IN THE UMAT						 C
C																				 C
C -------------------------------------------------------------------------------- C
C																				 C
C	QQQQ_POS, QQQQ_POS1															 C
C	------------- FOURTH-ORDER TENSORS, MATRIXES OF NTENS*NTENS					 C	
C																				 C
C	QQQQ_NEG, QQQQ_NEG1 														 C
C	------------- FOURTH-ORDER TENSORS, MATRIXES OF NTENS*NTENS					 C	
C																				 C
C     RRRR_POS, RRRR_POS1															 C
C	------------- FOURTH-ORDER TENSORS, MATRIXES OF NTENS*NTENS					 C
C																				 C	
C	RRRR_NEG, RRRR_NEG1															 C
C	------------- FOURTH-ORDER TENSORS, MATRIXES OF NTENS*NTENS					 C
C																				 C
C -------------------------------------------------------------------------------- C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
      DIMENSION EFF_STRESS_VECTOR(NTENS),EFF_STRESS_VECTOR_POS(NTENS),
	1 EFF_STRESS_VECTOR_NEG(NTENS),EFF_STRESS_TENSOR(NDI,NDI),
	2 EFF_STRESS_TENSOR_POS(NDI,NDI),EFF_STRESS_TENSOR_NEG(NDI,NDI),
	3 COMPLIANCE(NTENS,NTENS),PS(NDI,NDI),AN(NDI,NDI),HEA_PS(NDI),       
	4 STRESS_TENSOR(NDI,NDI),UNIT_STRESS_STRESS_TENSOR(NTENS,NTENS),
     5 UNIT_EFF_STRESS_TENSOR(NDI,NDI),UNIT_EFF_STRESS_VECTOR(NTENS),
     6 DAMAGE_TENSOR(NTENS,NTENS),UNIT_TENSOR_NTENS(NTENS,NTENS),
     7 UNIT_TENSOR_NDI(NDI,NDI),QQ_MAT1(NDI,NDI),QQ_MAT(NDI,NDI),
     8 QQQQ_POS(NTENS,NTENS),QQQQ_POS1(NTENS,NTENS),QQ_VECTOR(NTENS),
	9 QQQQ_NEG(NTENS,NTENS),RRRR_POS(NTENS,NTENS),UNIT_TENSOR_3(3,3),
     1 RRRR_POS1(NTENS,NTENS),RRRR_NEG(NTENS,NTENS)
C -------------------------------------------------------------------------------- C
      PARAMETER (ZERO=0.0D0,ONE=1.0D0,TWO=2.0D0,THREE=3.0D0,FOUR=4.0D0,
	1 SIX=6.0D0,TOLER=1.0D-6)
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C -------------------------------------------------------------------------------- C
C																				 C
C				CONSTANTS USED IN THE DAMAGE CONSTITUTIVE MODEL					 C
C																				 C
C -------------------------------------------------------------------------------- C
C																				 C
C     PROPS(1) ------- E, ELASTIC MODULE											 C
C     PROPS(2) ------- NU, POSSON RATIO											 C
C	PROPS(3) ------- THE RATIO OF EQUI-BIAXIAL COMPRESSIVE STRENGTH TO			 C
C					 AXIAL COMPRESSIVE STRENGTH									 C
C	PROPS(4) ------- FT_ELASTIC, THE LINEAR ELASTIC TENSILE STRESS				 C
C	PROPS(5) ------- FC_ELASTIC, THE LINEAR ELASTIC COMPRESSIVE STRESS			 C
C	PROPS(6) ------- GF, FRACTURE ENERGY										 C
C	PROPS(7) ------- AS, PARAMETER IN THE SHEAR DAMAGE VARIABLE					 C
C	PROPS(8) ------- BS, PARAMETER IN THE SHEAR DAMAGE VARIABLE					 C
C	PROPS(9) ------- PLASTIC_FACTOR, THE PLASTIC FACTOR							 C
C																				 C	
C -------------------------------------------------------------------------------- C
C																				 C
C							ELASTIC PROPERTIES									 C
C																				 C
C -------------------------------------------------------------------------------- C
	EMOD=PROPS(1)
      ENU=PROPS(2)
      IF((ENU .GT. 0.4999) .AND. (ENU .LT. 0.5001)) ENU=0.499
      EBULK3=EMOD/(ONE-TWO*ENU)
      EG2=EMOD/(ONE+ENU)
      EG=EG2/TWO
      EG3=THREE*EG
      ELAM=(EBULK3-EG2)/THREE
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
	FT_ELASTIC=PROPS(4)
	THRESHOLD_TENSILE0=FT_ELASTIC
C -------------------------------------------------------------------------------- C
	FC_ELASTIC=PROPS(5)
	THRESHOLD_SHEAR0=(ONE-ALPHA)*FC_ELASTIC
C -------------------------------------------------------------------------------- C
C																				 C
C					PARAMETERS IN THE TENSILE DAMAGE SCALAR						 C
C																				 C
C -------------------------------------------------------------------------------- C
C	GF=PROPS(6)
C	AT=GF*EMOD/(CELENT*FT_ELASTIC*FT_ELASTIC)-ONE/TWO
C -------------------------------------------------------------------------------- C
C	IF (AT .LT. TOLER) THEN
C		WRITE (6,5)
C5		FORMAT (//,30X,'***ERROR -- THE FRACTURE ENERGY IS NOT' 
C	1			'APPROPRIATE,PLEASE CHECK IT AGAIN!!')
C		CALL XIT
C	ENDIF
C -------------------------------------------------------------------------------- C
C	AT=ONE/AT
	AT=PROPS(6)
C -------------------------------------------------------------------------------- C
C																				 C
C					 PARAMETERS IN THE SHEAR DAMAGE SCALAR						 C
C																				 C
C -------------------------------------------------------------------------------- C
	AS=PROPS(7)
	BS=PROPS(8)
C -------------------------------------------------------------------------------- C
C																				 C
C					   			  PLASTIC FACTOR								 C
C																				 C
C -------------------------------------------------------------------------------- C
	PLASTIC_FACTOR=PROPS(9)
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C							     ELASTIC STIFFNESS								 C
C																				 C
C -------------------------------------------------------------------------------- C
      DDSDDE=ZERO
C -------------------------------------------------------------------------------- C
      DO 20 K1=1,NDI
		DO 10 K2=K1+1,NDI
			DDSDDE(K2,K1)=ENU*EMOD/(ONE-ENU*ENU)
			DDSDDE(K1,K2)=ENU*EMOD/(ONE-ENU*ENU)
			IF (NDI .EQ. 3) THEN
				DDSDDE(K2,K1)=ELAM
				DDSDDE(K1,K2)=ELAM
			ENDIF
10		CONTINUE
		DDSDDE(K1,K1)=EMOD
		IF (NDI .EQ. 3) DDSDDE(K1,K1)=EG2+ELAM
20    CONTINUE
      DO 30 K1=NDI+1,NTENS
		DDSDDE(K1,K1)=EG
30    CONTINUE
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C								  COMPLIANCE MATRIX								 C
C																				 C
C -------------------------------------------------------------------------------- C
	COMPLIANCE=ZERO
C -------------------------------------------------------------------------------- C
      DO 60 K1=1,NDI
		DO 50 K2=K1+1,NDI
			COMPLIANCE(K2,K1)=-ENU/EMOD
			COMPLIANCE(K1,K2)=-ENU/EMOD
50		CONTINUE
		COMPLIANCE(K1,K1)=ONE/EMOD
60    CONTINUE
      DO 70 K1=NDI+1,NTENS
		COMPLIANCE(K1,K1)=TWO*(ONE+ENU)/EMOD
70    CONTINUE
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C						  RECOVER THE STATE VARIABLES							 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C					EFFECTIVE STRESS VECTOR OF PREVIOUS TIME					 C
C																				 C
C -------------------------------------------------------------------------------- C
      DO 100 K1=1,NTENS
		EFF_STRESS_VECTOR(K1)=STATEV(K1)		
100    CONTINUE
C -------------------------------------------------------------------------------- C
C																				 C
C					TENSILE DAMAGE THRESHOLD OF PREVIOUS TIME					 C
C																				 C
C -------------------------------------------------------------------------------- C
	THRESHOLD_TENSILE=STATEV(NTENS+1)
	THRESHOLD_TENSILE=MAX(THRESHOLD_TENSILE,THRESHOLD_TENSILE0)
C -------------------------------------------------------------------------------- C
C																				 C
C					 SHEAR DAMAGE THRESHOLD OF PREVIOUS TIME					 C
C																				 C
C -------------------------------------------------------------------------------- C
	THRESHOLD_SHEAR=STATEV(NTENS+2)
	THRESHOLD_SHEAR=MAX(THRESHOLD_SHEAR,THRESHOLD_SHEAR0)
C -------------------------------------------------------------------------------- C
C																				 C
C					 TENSILE DAMAGE SCALAR OF PREVIOUS TIME						 C
C																				 C
C -------------------------------------------------------------------------------- C
	DAMAGE_TENSILE=STATEV(NTENS+3)
C -------------------------------------------------------------------------------- C
C																				 C
C					  SHEAR DAMAGE SCALAR OF PREVIOUS TIME						 C
C																				 C
C -------------------------------------------------------------------------------- C
	DAMAGE_SHEAR=STATEV(NTENS+4)
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C			THE FOLLOWING IS TO CALCULATE THE EFFECTIVE STRSSS TENSOR			 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C					CALCULATE THE TRIAL EFFECTIVE STRESS VECTOR,				 C
C				  WHICH ALSO IS THE ELASTIC EFFECTIVE STRESS VECTOR				 C
C																				 C
C -------------------------------------------------------------------------------- C
      EFF_STRESS_VECTOR=EFF_STRESS_VECTOR+MATMUL(DDSDDE,DSTRAN)
C -------------------------------------------------------------------------------- C
C																				 C
C			THE MODIFIED FACTOR OF ELASTIC EFFCTIVE STRESS TENSOR IS 1.0		 C
C																				 C
C -------------------------------------------------------------------------------- C
	FACTOR_MOD=ONE
C -------------------------------------------------------------------------------- C
C																				 C
C		  TRANSFORM THE TRIAL EFFECTIVE STRESS VECTOR INTO TRIAL EFFECTIVE		 C 
C								  STRESS TENSOR									 C
C																				 C
C -------------------------------------------------------------------------------- C
	CALL SVTM(EFF_STRESS_VECTOR,EFF_STRESS_TENSOR,NDI)
C -------------------------------------------------------------------------------- C
C																				 C
C			SPLIT THE TRIAL EFFECTIVE STRESS TENSOR INTO TENSILE AND			 C 
C							 COMPRESSIVE COMPONENTS								 C
C																				 C
C -------------------------------------------------------------------------------- C
	CALL SPLIT(EFF_STRESS_TENSOR,EFF_STRESS_TENSOR_POS,
	1		   EFF_STRESS_TENSOR_NEG,NDI,PS,AN)
C -------------------------------------------------------------------------------- C
C																				 C
C		CALCULATE EQUIVALENT TENSILE DAMAGE ENERGY RELEASE RATE(ETDERR)			 C
C																				 C
C -------------------------------------------------------------------------------- C	
	CALL ETDERR(EFF_STRESS_TENSOR,EFF_STRESS_TENSOR_POS,ENU,EMOD,
	1		    ENERGY_TENSILE,NDI)

C -------------------------------------------------------------------------------- C
C																				 C
C		CALCULATE EQUIVALENT  SHEAR DAMAGE ENERGY RELEASE RATE BASED ON THE		 C 
C						  TRIAL EFFECTIVE STRSS TENSOR							 C
C																				 C
C -------------------------------------------------------------------------------- C
	CALL ESDERR(EFF_STRESS_TENSOR,ALPHA,EMOD,ENERGY_SHEAR,
	1			EFF_STRESS_TRACE,EFF_STRESS_INV2,NDI)
C -------------------------------------------------------------------------------- C
C																				 C		
C		  JUDGE WHETHER THE PLASTIC FACTOR IS LARGER THAN 0.0, IF SO, THE		 C
C					COMPRESSIVE PLASTIC STRAIN IS INTRODUCED					 C
C																				 C
C -------------------------------------------------------------------------------- C
	IF(PLASTIC_FACTOR .GT. ZERO) THEN
C -------------------------------------------------------------------------------- C
C																				 C
C		 JUDGE WHETHER THE EQUILENT SHEAR DAMAGE ENERGY RELEASE RATE AT			 C
C		  THIS TIME IS LARGER THAN THE ONE AT THE PREVIOUS TIME. IF SO,			 C
C								  DAMAGE EVOLVES								 C
C																				 C
C -------------------------------------------------------------------------------- C
		IF(ENERGY_SHEAR .GT. THRESHOLD_SHEAR) THEN
C -------------------------------------------------------------------------------- C
C																				 C
C			  CALCULATE THE LENGTH OF TRIAL EFFCTIVE STRESS TENSOR				 C
C																				 C
C -------------------------------------------------------------------------------- C
			CALL DOTMATMUL(EFF_STRESS_TENSOR,EFF_STRESS_TENSOR,
	1					   EFF_STRESS_LENGTH,NDI)
C -------------------------------------------------------------------------------- C
			EFF_STRESS_LENGTH=SQRT(EFF_STRESS_LENGTH)
C -------------------------------------------------------------------------------- C
C																				 C
C				CALCULATE THE UNIT TRIAL EFFCTIVE STRESS TENSOR					 C
C																				 C
C -------------------------------------------------------------------------------- C			
			UNIT_EFF_STRESS_TENSOR=EFF_STRESS_TENSOR/
	1							   EFF_STRESS_LENGTH
C -------------------------------------------------------------------------------- C
C																				 C
C			 TRANSFORM THE UNIT TRIAL EFFCTIVE STRESS TENSOR INTO				 C 
C							    STRESS VECTOR									 C
C																				 C
C -------------------------------------------------------------------------------- C	
			CALL SMTV(UNIT_EFF_STRESS_VECTOR,UNIT_EFF_STRESS_TENSOR,
	1				  NDI)
C -------------------------------------------------------------------------------- C
C																				 C
C			CALL CULCULATE THE DOT PRODUCT OF UNIT_EFF_STRESS_VECTOR 			 C
C						AND	THE STRAIN INCREMENT VECTOR							 C 
C																				 C
C -------------------------------------------------------------------------------- C
			UNIT_STRESS_DSTRAN=DOT_PRODUCT(UNIT_EFF_STRESS_VECTOR,
	1						   DSTRAN)
C -------------------------------------------------------------------------------- C
C																				 C
C			JUDGE WHETHER THE UNIT_STRESS_DSTRAN IS LARGER THAN 0.0				 C
C			IF SO, THEN THE EVOLUTION OF PLASTIC STRAIN IS POSSIBLE				 C 
C																				 C
C -------------------------------------------------------------------------------- C
			IF(UNIT_STRESS_DSTRAN .GT. ZERO) THEN
				HEA_DDAMAGE_SHEAR=ONE
C -------------------------------------------------------------------------------- C
C																				 C
C		 CALCULATE THE MODIFIED FACTOR OR TRIAL EFFCTIVE STRESS TENSOR			 C
C																				 C
C -------------------------------------------------------------------------------- C
				CALL HEAVISIDE(UNIT_STRESS_DSTRAN,
	1						   HEA_UNIT_STRESS_DSTRAN)
C -------------------------------------------------------------------------------- C
				FACTOR_MOD=ONE-PLASTIC_FACTOR*EMOD*HEA_DDAMAGE_SHEAR*
	1					   HEA_UNIT_STRESS_DSTRAN*UNIT_STRESS_DSTRAN/
     2					   EFF_STRESS_LENGTH
C -------------------------------------------------------------------------------- C
C																				 C
C			IF FACTOR_MOD IS LESS THAN 0.0, THEN EXIT THE CALCULATION			 C
C																				 C
C -------------------------------------------------------------------------------- C
				IF (FACTOR_MOD .LE. ZERO) THEN
					WRITE (6,120)
120					FORMAT (//,30X,'***ERROR -- THE MODIFIED FACTOR'
	1						'MUST BE IN (0.0,1.0]!!')
					CALL XIT
				ENDIF
C -------------------------------------------------------------------------------- C
C																				 C
C			IF ENERGY_SHEAR IS LESS THAN THRESHOLD_SHEAR, THEN NO SHEAR 		 C 
C		   DAMAGE AND PLASTICSTRAIN EVOLUTION EXIST, THE EFFECTIVE STRESS 		 C
C		   IS ELASTIC EFFECTIVESTRESS, AND THE FACTOR_MOD IS RESET TO 1.0		 C
C																				 C
C -------------------------------------------------------------------------------- C
				IF((FACTOR_MOD*ENERGY_SHEAR) .LT. THRESHOLD_SHEAR) 
	1				FACTOR_MOD=ONE
C -------------------------------------------------------------------------------- C
			ENDIF
C -------------------------------------------------------------------------------- C
		ENDIF
C -------------------------------------------------------------------------------- C
	ENDIF
C -------------------------------------------------------------------------------- C
C																				 C
C			THE ABOVE IS TO CALCULATE THE EFFECTIVE STRESS TENSOR				 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C		THE FOLLOWING IS TO UPDATE THE STRESS TENSOR AND TRANSFORM IT			 C 
C							INTO STRESS	VECTOR									 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C					CALCULATE THE VARIABLES AT THIS TIME						 C
C																				 C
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
C																				 C
C		   TRANSFORM EFFECTIVE STRESS TENSOR TO EFFECTIVE STRESS VECTOR			 C
C																				 C
C -------------------------------------------------------------------------------- C
	CALL SMTV(EFF_STRESS_VECTOR,EFF_STRESS_TENSOR,NDI)
	CALL SMTV(EFF_STRESS_VECTOR_POS,EFF_STRESS_TENSOR_POS,NDI)
	CALL SMTV(EFF_STRESS_VECTOR_NEG,EFF_STRESS_TENSOR_NEG,NDI)
C -------------------------------------------------------------------------------- C
C																				 C
C	  JUDGE WHETHER ENERGY_TENSILE AT THIS TIME IS LARGER THAN THE THRESHOLD,	 C
C	   IF SO,THE TENSILE DAMAGE THRESHOLD AND THE DAMAGE SCALAR ARE UPDATED		 C 
C																				 C
C -------------------------------------------------------------------------------- C
	IF (ENERGY_TENSILE .GT. THRESHOLD_TENSILE) THEN
		NFLAG_TENSILE=1
		THRESHOLD_TENSILE=ENERGY_TENSILE
		TENSILE_ENERGY_RATIO=THRESHOLD_TENSILE0/THRESHOLD_TENSILE
C -------------------------------------------------------------------------------- C
		DAMAGE_TENSILE=ONE-TENSILE_ENERGY_RATIO*
	1				   EXP(AT*(ONE-ONE/TENSILE_ENERGY_RATIO))
C -------------------------------------------------------------------------------- C
		HT=(AT*THRESHOLD_TENSILE+THRESHOLD_TENSILE0)*EXP(AT*
	1	   (ONE-ONE/TENSILE_ENERGY_RATIO))/(THRESHOLD_TENSILE**TWO)
C -------------------------------------------------------------------------------- C
	ELSE
		NFLAG_TENSILE=0
	ENDIF
C -------------------------------------------------------------------------------- C
C																				 C
C	 JUDGE WHETHER ENERGY_SHEAR AT THIS TIME IS LARGER THAN THE THRESHOLD,		 C
C	  IF SO,THE SHEAR DAMAGE THRESHOLD AND THE DAMAGE SCALAR ARE UPDATED		 C 
C																				 C
C -------------------------------------------------------------------------------- C
	IF (ENERGY_SHEAR .GT. THRESHOLD_SHEAR) THEN
		NFLAG_SHEAR=1
		THRESHOLD_SHEAR=ENERGY_SHEAR
		SHEAR_ENERGY_RATIO=THRESHOLD_SHEAR0/THRESHOLD_SHEAR
C -------------------------------------------------------------------------------- C
		DAMAGE_SHEAR=ONE-(ONE-AS)*SHEAR_ENERGY_RATIO-
	1				 AS*EXP(BS*(ONE-ONE/SHEAR_ENERGY_RATIO))
C -------------------------------------------------------------------------------- C
		HS=(ONE-AS)*THRESHOLD_SHEAR0/(THRESHOLD_SHEAR**TWO)+AS*BS/
	1	   THRESHOLD_SHEAR0*EXP(BS*(ONE-ONE/SHEAR_ENERGY_RATIO))
C -------------------------------------------------------------------------------- C
	ELSE
		NFLAG_SHEAR=0
	ENDIF
C -------------------------------------------------------------------------------- C
C																				 C
C							UPDATE THE STRESS TENSOR							 C
C																				 C
C -------------------------------------------------------------------------------- C
	STRESS=(ONE-DAMAGE_TENSILE)*EFF_STRESS_VECTOR_POS+
	1	   (ONE-DAMAGE_SHEAR)*EFF_STRESS_VECTOR_NEG
C -------------------------------------------------------------------------------- C
C																				 C
C		THE ABOVE IS TO UPDATE THE STRESS TENSOR AND TRANSFORM IT INTO			 C
C								STRESS VECTOR									 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C		 THE FOLLOWING IS TO CALCULATE THE TANGENT STIFFENNESS MATRIX,			 C
C					 NAMELY, THE JACOBI MATRIX(DDSDDE)							 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C		IF FACTOR_MOD IS 1.0, THEN NO EVOLUTION OF PLASTIC STRAIN EXISTS		 C
C																				 C
C -------------------------------------------------------------------------------- C
     	IF (FACTOR_MOD .NE. ONE) THEN
C -------------------------------------------------------------------------------- C
C																				 C
C			CALCULATE THE CROSSS PRODUCT OF EFFECTIVE STRESS TENSOR				 C
C																				 C
C -------------------------------------------------------------------------------- C
		CALL XYT(UNIT_EFF_STRESS_VECTOR,UNIT_EFF_STRESS_VECTOR,
	1			 UNIT_STRESS_STRESS_TENSOR,NTENS)
C -------------------------------------------------------------------------------- C
C																				 C
C		CALCULATE THE EFFECTIVE ELASTOPLASTIC TANGENT STIFFENNESS MATRIX		 C	
C																				 C
C -------------------------------------------------------------------------------- C
		TEMP=(ONE-FACTOR_MOD)*EFF_STRESS_LENGTH/UNIT_STRESS_DSTRAN
		DDSDDE=DDSDDE-TEMP*UNIT_STRESS_STRESS_TENSOR
C -------------------------------------------------------------------------------- C
	ENDIF
C -------------------------------------------------------------------------------- C
	DDSDDE((NDI+1):NTENS,:)=TWO*DDSDDE((NDI+1):NTENS,:)
C -------------------------------------------------------------------------------- C
C																				 C
C		  CALCULATE THE FORTH-ORDER TENSOR QQQQ_POS WHICH SATISFIES THE			 C 
C		EQUATION: D(EFF_STRESS_TENSOR_POS)=QQQQ_POS:D(EFF_STRESS_TENSOR)		 C
C																				 C
C -------------------------------------------------------------------------------- C
C																				 C
C								  CALCULATE QQQQ								 C
C																				 C
C -------------------------------------------------------------------------------- C
	DO 150 K1=1,NDI
		CALL HEAVISIDE(PS(K1,K1),HEA_PS(K1))
150	CONTINUE
C -------------------------------------------------------------------------------- C
	QQQQ_POS=ZERO
	QQQQ_NEG=ZERO
C -------------------------------------------------------------------------------- C
	DO 210 K1=1,NDI
		CALL XYT(AN(:,K1),AN(:,K1),QQ_MAT,NDI)
		CALL SMTV(QQ_VECTOR,QQ_MAT,NDI)
		CALL XYT(QQ_VECTOR,QQ_VECTOR,QQQQ_POS1,NTENS)
C -------------------------------------------------------------------------------- C
		QQQQ_POS=QQQQ_POS+HEA_PS(K1)*QQQQ_POS1
		QQQQ_NEG=QQQQ_NEG+(ONE-HEA_PS(K1))*QQQQ_POS1
C -------------------------------------------------------------------------------- C
		DO 200 K2=K1+1,NDI
			CALL XYT(AN(:,K1),AN(:,K2),QQ_MAT,NDI)
			CALL XYT(AN(:,K2),AN(:,K1),QQ_MAT1,NDI)
			QQ_MAT=(QQ_MAT+QQ_MAT1)/TWO	
			CALL SMTV(QQ_VECTOR,QQ_MAT,NDI)
			CALL XYT(QQ_VECTOR,QQ_VECTOR,QQQQ_POS1,NTENS)
C -------------------------------------------------------------------------------- C
			IF (ABS(PS(K1,K1)-PS(K2,K2)) .LT. TOLER) THEN
			 IF((PS(K1,K1) .GT. ZERO) .OR. (PS(K2,K2) .GT. ZERO)) THEN
				TEMP=ONE
   		     ELSE
				TEMP=ZERO
			 ENDIF
			ELSE
		     TEMP=(HEA_PS(K1)*PS(K1,K1)-HEA_PS(K2)*PS(K2,K2))/
	1			  (PS(K1,K1)-PS(K2,K2))
			ENDIF
C -------------------------------------------------------------------------------- C
			QQQQ_POS=QQQQ_POS+TWO*TEMP*QQQQ_POS1
			QQQQ_NEG=QQQQ_NEG+TWO*(ONE-TEMP)*QQQQ_POS1
C -------------------------------------------------------------------------------- C
200		CONTINUE
C -------------------------------------------------------------------------------- C
210	CONTINUE
C -------------------------------------------------------------------------------- C
	DAMAGE_TENSOR=(ONE-DAMAGE_TENSILE)*QQQQ_POS+
	1			  (ONE-DAMAGE_SHEAR)*QQQQ_NEG
C -------------------------------------------------------------------------------- C
C																				 C
C					CALCUALTE THE FORTH-ORDER TENSOR RRRR_POS					 C
C																				 C
C -------------------------------------------------------------------------------- C
	IF (NFLAG_TENSILE .NE. 1) THEN
		RRRR_POS=ZERO
C -------------------------------------------------------------------------------- C
	ELSE
		CALL XYT(EFF_STRESS_VECTOR_POS,EFF_STRESS_VECTOR_POS,RRRR_POS,
	1			 NTENS)
C -------------------------------------------------------------------------------- C
		COMPLIANCE((NDI+1):NTENS,:)=ONE/TWO*
	1								COMPLIANCE((NDI+1):NTENS,:)
		RRRR_POS=MATMUL(RRRR_POS,COMPLIANCE)
C -------------------------------------------------------------------------------- C
		CALL XYT(EFF_STRESS_VECTOR_POS,EFF_STRESS_VECTOR,RRRR_POS1,
	1			 NTENS)
C -------------------------------------------------------------------------------- C
		RRRR_POS1=MATMUL(RRRR_POS1,COMPLIANCE)
C -------------------------------------------------------------------------------- C
		QQQQ_POS((NDI+1):NTENS,:)=TWO*QQQQ_POS((NDI+1):NTENS,:)
		RRRR_POS1=MATMUL(RRRR_POS1,QQQQ_POS)
C -------------------------------------------------------------------------------- C
		RRRR_POS=RRRR_POS+RRRR_POS1
C -------------------------------------------------------------------------------- C
		RRRR_POS=EMOD*HT/(TWO*ENERGY_TENSILE)*RRRR_POS
C -------------------------------------------------------------------------------- C
	ENDIF
C -------------------------------------------------------------------------------- C
C																				 C
C					CALCUALTE THE FORTH-ORDER TENSOR RRRR_NEG					 C
C																				 C
C -------------------------------------------------------------------------------- C
	IF (NFLAG_SHEAR .NE. 1) THEN
		RRRR_NEG=ZERO
	ELSE
		CALL UNIT(UNIT_TENSOR_NDI,NDI)
		TEMP1=ALPHA-EFF_STRESS_TRACE/(TWO*EFF_STRESS_INV2)
		TEMP2=THREE/(TWO*EFF_STRESS_INV2)
		QQ_MAT=TEMP1*UNIT_TENSOR_NDI+TEMP2*EFF_STRESS_TENSOR
C -------------------------------------------------------------------------------- C
		CALL SMTV(QQ_VECTOR,QQ_MAT,NDI)
		CALL XYT(EFF_STRESS_VECTOR_NEG,QQ_VECTOR,RRRR_NEG,NTENS)
		RRRR_NEG=HS*RRRR_NEG
	ENDIF
C -------------------------------------------------------------------------------- C
C -------------------------------------------------------------------------------- C
	DAMAGE_TENSOR=DAMAGE_TENSOR-(RRRR_POS+RRRR_NEG)
C -------------------------------------------------------------------------------- C
C																				 C
C								CALCUALTE DDSDDE								 C
C																				 C
C -------------------------------------------------------------------------------- C
	DDSDDE=MATMUL(DAMAGE_TENSOR,DDSDDE)
C -------------------------------------------------------------------------------- C
C																				 C
C					THE ABOVE IS TO CALCUALTE THE DDSDDE!!						 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C	
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C						  STORE THE STATE VARIABLES								 C
C																				 C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C					 EFFECTIVE STRESS VECTOR OF THIS TIME						 C
C																				 C
C -------------------------------------------------------------------------------- C
	DO 250 K1=1,NTENS
		STATEV(K1)=EFF_STRESS_VECTOR(K1)		
250   CONTINUE
C -------------------------------------------------------------------------------- C
C																				 C
C						DAMAGE THRESHOLDS OF THIS TIME							 C
C																				 C
C -------------------------------------------------------------------------------- C
	STATEV(NTENS+1)=THRESHOLD_TENSILE
	STATEV(NTENS+2)=THRESHOLD_SHEAR
C -------------------------------------------------------------------------------- C
C																				 C
C						DAMAGE SCALARS OF PREVIOUS TIME							 C
C																				 C
C -------------------------------------------------------------------------------- C
	STATEV(NTENS+3)=DAMAGE_TENSILE
	STATEV(NTENS+4)=DAMAGE_SHEAR
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
	RETURN
	END
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C
C																				 C
C						SUBROUTINES WHICH ARE USED IN THE UMAT					 C
C																				 C
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C
C																				 C
C								 SUBROUTINE HEAVISIDE							 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE HEAVISIDE(X,Y)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
	PARAMETER (ZERO=0.0D0,ONE=1.0D0)
	IF(X .GT. ZERO) Y=ONE
	IF(X .LE. ZERO) Y=ZERO
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C				   SUBROUTINE UNIT IS TO OBTAIN A UNIT MATRIX					 C
C							NAMELY, IDENTITY TENSOR								 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE UNIT(A,N)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
	DIMENSION A(N,N)
	PARAMETER (ZERO=0.0D0,ONE=1.0D0)
	A=ZERO
	DO 300 K1=1,N
		A(K1,K1)=ONE
300	CONTINUE
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C		SUBROUTINE SVTM IS TO TRANSFORM A STRESS VECTOR(NTENS) INTO A			 C
C				 SECOND-ORDER SYMMTRIC STRESS TENSOR(N,N)						 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SVTM(VECTOR,TENSOR,N)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
	DIMENSION VECTOR((N*N+N)/2),TENSOR(N,N)
	I=N+1
C -------------------------------------------------------------------------------- C
	DO 410 K1=1,N
		TENSOR(K1,K1)=VECTOR(K1)
		DO 400 K2=K1+1,N
			TENSOR(K1,K2)=VECTOR(I)
			TENSOR(K2,K1)=VECTOR(I)	
			I=I+1
400		CONTINUE
410	CONTINUE
	RETURN
	END
C -------------------------------------------------------------------------------- C
C																				 C
C		SUBROUTINE SMTV IS TO TRANSFORM A SECOND-ORDER SYMMTRIC STRESS			 C
C					TENSOR(N,N) INTO A STRESS VECTOR(NTENS)						 C 
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SMTV(VECTOR,TENSOR,N)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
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
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C		SUBROUTINE XYT TO CALCULATE THE PRODUCT OF A CULOMN VECTOR AND A		 C
C					  ROW VECTOR,THE RESULT IS A MATRIX							 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE XYT(A,B,C,N)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
	DIMENSION A(N),B(N),C(N,N)
	DO 510 K1=1,N
		DO 500 K2=1,N
			C(K1,K2)=A(K1)*B(K2)
500		CONTINUE
510	CONTINUE	
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C		   SUBROUTINE SJACOBI IS USED TO CALCULATE THE EIGENVALUES AND			 C
C			  THE CORRESPONGDING EIGENVECTORS OF A SYMMETRIC MATRIX				 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SJACOBI(A,N,EPS,V,L)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
	DIMENSION A(N,N),V(N,N)
	PARAMETER (ZERO=0.0D0,ONE=1.0D0,TWO=2.0D0)
	INTEGER P,Q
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
C																				 C
C			SUBROUTINE SPLIT IS TO CALCULATE THE PRINCIPAL VALUES AND			 C
C		   DIRECTIONS OF THE EFFECTIVE STRESS TENSOR, AND SPLIT IT INTO			 C
C					   TENSILE AND COMPRESSIVE COMPONENT						 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE SPLIT(S,S_TEN,S_COM,N,PS,AN)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
	DIMENSION S(N,N),S_TEN(N,N),S_COM(N,N),PS(N,N),PS_TEN(N,N),
	1 AN(N,N),HEA_PS(N)
	PARAMETER (ZERO=0.0D0,EPS=1.0D-4)
C -------------------------------------------------------------------------------- C
C																				 C
C		  OBTAIN THE EIGENVALUES AND CORESPONNG EIGENVECTORS OF STRESS			 C
C									TENSOR										 C
C																				 C
C -------------------------------------------------------------------------------- C
	PS=S
	PS_TEN=ZERO
C -------------------------------------------------------------------------------- C
	CALL SJACOBI(PS,N,EPS,AN,L)
C -------------------------------------------------------------------------------- C
	IF (L .NE. 0) THEN
		DO 700 K1=1,N
			IF (PS(K1,K1) .GT. ZERO) PS_TEN(K1,K1)=PS(K1,K1)
700		CONTINUE
		S_TEN=MATMUL(AN,PS_TEN)
		S_TEN=MATMUL(S_TEN,TRANSPOSE(AN))
		S_COM=S-S_TEN
	ENDIF	
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C
C		 SUBROUTINE DOTMATMUL IS TO CALCUALTE THE DOT PRODUCT OF TWO			 C 
C				SECOND-ORDER TENSOR, THE RESULT IS A SCALAR						 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE DOTMATMUL(A,B,C,N)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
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
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C	
C			 SUBROUTINE ETDERR TO CALCULATE EQUILENT TENSILE DAMAGE				 C
C						  ENERGY RELEASE RATE(EDERR)							 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE ETDERR(S,S1,ENU,EMOD,Y,N)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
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
	Y=(ONE+ENU)*Y-ENU*TRACE*TRACE1
	Y=SQRT(Y)
	RETURN
	END
C XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX C
C																				 C	
C			  SUBROUTINE ESDERR TO CALCULATE EQUILENT SHEAR DAMAGE				 C
C						   ENERGY RELEASE RATE(EDERR)							 C
C																				 C
C -------------------------------------------------------------------------------- C
	SUBROUTINE ESDERR(A,ALPHA,EMOD,Y,A_TRACE,A_INV2,N)
C -------------------------------------------------------------------------------- C
	INCLUDE 'ABA_PARAM.INC'
C -------------------------------------------------------------------------------- C
	DIMENSION A(N,N)
	PARAMETER (ZERO=0.0D0,TWO=2.0D0,THREE=3.0D0)
	A_TRACE=ZERO
	DO 850 K1=1,N
		A_TRACE=A_TRACE+A(K1,K1)
850	CONTINUE
	CALL DOTMATMUL(A,A,A_INV2,N)
	A_INV2=A_INV2-A_TRACE*A_TRACE/THREE
	A_INV2=SQRT(THREE/TWO*A_INV2)
	Y=ALPHA*A_TRACE+A_INV2
	END
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C 
C																				 C
C								PROGRAMMED BY LUKE								 C
C									 2003/05									 C
C																				 C
C $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$ C