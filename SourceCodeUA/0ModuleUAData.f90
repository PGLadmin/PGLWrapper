!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE ModelSettings ! Keep everything in one place so adding a model is easier. See also QUERYMODEL(PGLDLL.f90).
	Integer, PARAMETER :: nModels=23
	integer nParInert(nModels),nParAssoc(nModels),nParPolar(nModels),nParMix(nModels) !
	Character*15 EosName(nModels)
	!              1     2       3       4          5          6         7           8              9        10
	data EosName/'PR','ESD96','PRWS','ESD-MEM2','SPEADMD','FloryMEM2',' NRTL','SpeadGamMEM2','SPEAD11','PcSaft',&
			'tcPRq','EgcESD','EgcEsdTb','TffSPEAD','EgcPcSaft','EgcPcSafTb','tcPR-GE(W)','MEMSCED','LsgMem2','SptPcSaft',&
	!             11    12      13         14          15          16             17        18       19        20
			'tcPPR78','NRTLPA','ESD2'/
	!             21    22      23         24          25          26             27        28       29        30
	!               1 2 3 4 5  6 7 8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23
	data nParInert /0,3,0,3,11,0,0,11,0, 3, 4, 3,11, 0, 3, 3, 3, 3, 3, 3, 3, 0, 3/	! e.g. m, sigma, eps/kB. for PcSaft & ESD
	data nParAssoc /0,2,0,2, 0,0,0, 0,0, 2, 0, 2, 0, 0, 2, 2, 2, 2, 2, 2, 2, 6, 2/	! GC&Tff EOS's have zero adj par's
	data nParPolar /0,0,0,0, 0,0,0, 0,0, 2, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1/	! GC&Tff EOS's have zero adj par's
	data nParMix   /1,1,3,1, 1,1,1, 1,1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 2, 1, 1, 3, 2/	! Mostly kij.
	! nParMix:
    !    PcSaft(10): lij(Tang-Gross,2010) and kij_assoc are also defined but we don't use them in PGLDLL for now. JRE 20230822
    !    tcPRq(11): kij (for now, could include betaij later). JRE 20210531
    !    PrLorraine(17): age0(1,2) and age0(2,1)
    !    LsgMem2(19): age0(1,2) and age0(2,1) for LSG. MEM2 parameters are assumed transferable.
	! Adding a new model: (1) Edit EosName(), nParInert,..,nParMix. (2) Add to UaFugiDefs. (3) Add to Get_EOS_ in PGLWrapperStartup
	!    (4) Update BipFile name if needed.
END MODULE ModelSettings
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE GlobConst
	!SAVE
	!PUBLIC
	USE ModelSettings, only: nModels, EosName ! defined in 0ModuleUAData.f90
	Implicit NONE
	DoublePrecision pi,twoPi,fourPi,avoNum,Rgas,RgasCal,kB,half,zeroTol,third,SQRT2,ONE
	Integer nmx,nCritSet
	Character*1 tabChar
	PARAMETER (nmx=55,pi=3.14159265359796d0,twoPi=2.d0*pi, fourPi = 4.d0*pi, half=0.5d0,third=1.d0/3,SQRT2=1.414213562373095d0,ONE=1.d0)
	PARAMETER (avoNum=602.214076d0,kB=0.01380649D0,Rgas=avoNum*kB,RgasCal=Rgas/4.184d0,zeroTol=1.D-12)
	          !avoNum[=]cm3/(nm3*mol), kB[=]MPa.nm3/K. cf. PGL6ed, Table 6.1
	!          https://www.nist.gov/si-redefinition
	PARAMETER (nCritSet=1882,tabChar=char(9)) ! This is the number of compounds that should be found in LoadCritParmsDb.
	!          Change this parameter if you add more compounds.	It must be consistent or you will get a LOAD error.
    !nmx is the max allowed number of Compounds
	!integer :: idComp(nmx),nsTypes(nmx),IDs(nsx),IDsBase(nmx,nsx),siteNum(nmx,maxTypes)
	!integer :: nComps !, nsTypesTot,iTPT,iFlagFF,nNormGrid

	DoublePrecision :: Tc(nmx),Tb(nmx), Pc(nmx), ACEN(nmx), Zc(nmx),TcEos(nmx), PcEos(nmx), ACENEos(nmx), ZcEos(nmx), rMw(nmx)
	DoublePrecision bVolCc_mol(nmx)	!vdW molar volume of molecule.
	DoublePrecision solParm(nmx)    !solubility parameter in (J/cm3)^0.5=MPa^0.5
	DoublePrecision vLiq(nmx)		!liquid molar volume in cm3/mol
	DoublePrecision tKmin(nmx)		!model's minimum recommended temperature, especially for P^vp. Only warning. e.g., SLE OK.
	DoublePrecision CpRes_R, CvRes_R, cmprsblty !cmprsblty=(dP/dRho)T*(1/RT)	= Z+rho*dZ/dRho
	character*255 masterDir,PGLinputDir,errMsgPass
    character(len=255) :: dumpFile = 'NUL'
	character*30 NAME(nmx)
	character*5 class(nmx) ! Allowed: norml,heavy,polar,assoc,Asso+,gases,siloa,salty,ormet,metal,inorg (cf. PGL6edClasses.xls)
    Logical, SAVE :: LOUD,CheckDLL,isTDE   !LOUD=.TRUE. means writing debug info. CheckDLL=.TRUE. means direct debug info to DebugDLL.txt; isTDE means the call is coming from TDE
	LOGICAL DEBUG, bESD, bTPT, bPcSaft
	integer ID(nmx), idCas(nmx), idTrc(nmx), iEosOpt, initEos, dumpUnit
	DoublePrecision etaPass
    DoublePrecision etaMax  !each EOS has a max value for eta, e.g. PR,TPT: etaMax=1-zeroTol. Set in the Get_ function for the EOS
	DoublePrecision etaPure(nmx) !store eta for each compound at P=0.1MPa and tKmin(K).
	Character*8  form7003
	Character*9  form600
	Character*13 form7103
	Character*11 form610
	Character*12 form601,form7013
	Character*13 form602,form7023,form7113
	Character*14 form611,form7123,form7133
	Character*15 form612,form613
	data form600,form601,form602/'(10E12.4)','(i8,10E12.4)','(2i8,9E12.4)'/
	data form610,form611,form612,form613/'(a,9E12.4)','(a,i8,9E12.4)','(a,2i8,9E12.4)','(a,3i8,9E12.4)'/
	data form7003,form7013,form7023/'(13f6.3)','(i8,12f6.3)','(2i8,11f6.3)'/
	data form7103,form7113,form7123,form7133/'(a,10f10.4)','(a,i8,9f9.4)','(a,2i8,9f9.4)','(a,3i8,7f6.3)'/
	!LOUD = .TRUE.		  !!!!!!!!!!!!!!! YOU CAN'T SET VARIABLES IN A MODULE, ONLY PARAMETERS AND DATA !!!!!!!!!!!!!
	!LOUD = .FALSE.
    !Need to expose for linking in PGLDLLTest.exe. Edit line to disable (e.g. add space before $) to compile in VS Code for PGLEOS.exe
    !DEC $ ATTRIBUTES DLLEXPORT :: masterDir,PGLinputDir
contains
	integer function SetNewEos(newEosOpt)
	!returns 0 if no error.
	!USE GlobConst ! eliminated because GlobConst contains SetNewEos.
	implicit none
	integer newEosOpt
	SetNewEos=0
	bESD=.FALSE.
	bTPT=.FALSE.
	bPcSaft=.FALSE.
	iEosOpt=newEosOpt
	return
	end function SetNewEos
	!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	FUNCTION ToUpper(str) RESULT(upperStr)
	  !Purpose: convert
	  IMPLICIT NONE
	  CHARACTER(LEN=*), INTENT(IN) :: str
	  CHARACTER(LEN=LEN(str)) :: upperStr
	  INTEGER :: i
	  upperStr = str
	  DO i = 1, LEN_TRIM(str)
		 IF (ICHAR(str(i:i)) >= ICHAR('a') .AND. ICHAR(str(i:i)) <= ICHAR('z')) THEN
			upperStr(i:i) = CHAR(ICHAR(str(i:i)) - 32)
		 END IF
	  END DO
	END FUNCTION ToUpper
END MODULE GlobConst
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE Assoc  ! This module is site-based (similar to Group Contribution (GC) basis). 1st Sums sites per molecule then  molecules.
	USE GlobConst, only:nmx,bTPT,bESD,iEosOpt,LOUD,dumpUnit,dumpFile ! nmx is the maximum number of compounds, typically 55.
	implicit NONE
	integer maxTypes,nsx,maxTypesGlobal,localPool
	PARAMETER (maxTypes=44,nsx=maxTypes,maxTypesGlobal=999)
    parameter(localPool=9999) !this must be long enough to cover all SpeadMd site types (e.g. 1401=methanol hydroxy)
	!maxTypes is the max # of site types for all molecules. maxTypes > sum^NC(count(Types))
	!nsx = maxTypes (dunno why redundant), nbx=Max Bonds,
	DoublePrecision eDonorKcal_mol(nmx,maxTypes),eAcceptorKcal_mol(nmx,maxTypes)
	DoublePrecision eHbKcal_mol(nmx,maxTypes) ! eHbKcal_mol=(eDonorKcal_mol+eAcceptorKcal_mol)/2
	DoublePrecision bondVolNm3(nmx,maxTypes),bondRate(nmx,maxTypes)
	Integer idType(nmx,maxTypes),nTypes(nmx),nTypesTot !nTypesTot = SUM( nTypes(i) ). Same type on diff molecule is distinct
	Integer nDonors(nmx,maxTypes),nAcceptors(nmx,maxTypes),nDegree(nmx,maxTypes)
	Integer localType(localPool),idLocalType(maxTypes)	!To accumulate site lists in Wertheim to minimize aBipAd,aBipDa size
	DoublePrecision aBipAD(maxTypes,maxTypes),aBipDA(maxTypes,maxTypes) !association bips
	DoublePrecision XA(nmx,maxTypes),XD(nmx,maxTypes),XC(nmx,maxTypes),cvAssoc
	LOGICAL LOUDERWert,bNeedFullWertheim

	!localType is an index of just the types occuring in the current mixture.
	!e.g. localType(101)=1 means that the 1st type encountered during reading the dbase was type 101.
	!idLocalType points back to localType for double-linking. E.g. idLocalType(1)=101.
TYPE ClassKAB
   CHARACTER(LEN=5) :: class
   DoublePrecision :: K, A, B
END TYPE ClassKAB
!JRE,doi.org/10.1021/acs.jced.3c00394
!This works like a python dictionary.
TYPE(ClassKAB), PARAMETER :: classTable(50) = (/ &
   ClassKAB("assol", 0.001d0, 3960.d0,1280.d0), &
   ClassKAB("Assol", 0.001d0, 3960.d0,1280.d0), &
   ClassKAB("asSol", 0.001d0, 1660.d0, 540.d0), &	!phenol
   ClassKAB("AsSol", 0.001d0, 3960.d0,1280.d0), &
   ClassKAB("polal", 0.001d0,    0.d0, 730.d0), &
   ClassKAB("poLal", 0.001d0,    0.d0, 730.d0), &
   ClassKAB("Polal", 0.001d0,    0.d0, 730.d0), &
   ClassKAB("PoLal", 0.001d0,    0.d0, 730.d0), &
   ClassKAB("asad1", 0.001d0, 6200.d0, 400.d0), &
   ClassKAB("asAd1", 0.001d0, 6200.d0, 400.d0), &
   ClassKAB("asad2", 0.001d0, 6200.d0, 400.d0), &
   ClassKAB("asAd2", 0.001d0, 6200.d0, 400.d0), &
   ClassKAB("asam1", 0.001d0, 1470.d0, 730.d0), &
   ClassKAB("Asam1", 0.001d0, 1470.d0, 730.d0), &
   ClassKAB("AsAm1", 0.001d0, 1470.d0, 730.d0), &
   ClassKAB("asAm1", 0.001d0, 1470.d0, 730.d0), &
   ClassKAB("asam2", 0.001d0, 1010.d0,1010.d0), &
   ClassKAB("Asam2", 0.001d0, 1010.d0,1010.d0), &
   ClassKAB("asAm2", 0.001d0, 1010.d0,1010.d0), &
   ClassKAB("AsAm2", 0.001d0, 1010.d0,1010.d0), &
   ClassKAB("poam3", 0.001d0,    0.d0,1940.d0), &
   ClassKAB("poAm3", 0.001d0,    0.d0, 740.d0), &
   ClassKAB("poles", 0.001d0,    0.d0, 900.d0), &
   ClassKAB("poLes", 0.001d0,    0.d0, 600.d0), &
   ClassKAB("heves", 0.001d0,    0.d0, 900.d0), &
   ClassKAB("heVes", 0.001d0,    0.d0, 600.d0), &
   ClassKAB("polet", 0.001d0,    0.d0,1020.d0), &
   ClassKAB("poLet", 0.001d0,    0.d0,1020.d0), &
   ClassKAB("hevet", 0.001d0,    0.d0,1020.d0), &
   ClassKAB("heVet", 0.001d0,    0.d0,1020.d0), &
   ClassKAB("polon", 0.001d0,    0.d0, 910.d0), &
   ClassKAB("poLon", 0.001d0,    0.d0, 910.d0), &
   ClassKAB("hevon", 0.001d0,    0.d0, 910.d0), &
   ClassKAB("heVon", 0.001d0,    0.d0, 910.d0), &
   ClassKAB("pocyn", 0.001d0,    0.d0, 990.d0), &
   ClassKAB("ponox", 0.001d0,   90.d0,   0.d0), &
   ClassKAB("poNox", 0.001d0,   90.d0,   0.d0), &
   ClassKAB("poAro", 0.001d0,    0.d0,  30.d0), &
   ClassKAB("polsh", 0.001d0, 2680.d0,   0.d0), &
   ClassKAB("posox", 0.001d0,    0.d0, 900.d0), &
   ClassKAB("asH2O",0.00156d0,3100.d0,2070.d0), &
   ClassKAB(" 1541", 0.001d0, 1650.d0,   0.d0), &
   ClassKAB(" 1911", 0.001d0,  975.d0,1675.d0), &
   ClassKAB(" 1922", 0.001d0,  400.d0, 400.d0), &
   ClassKAB(" 1844", 0.001d0,    0.d0,1000.d0), &
   ClassKAB(" 1876", 0.001d0,    0.d0,2250.d0), &
   ClassKAB("  908", 0.001d0, 1030.d0,   0.d0), &
   ClassKAB(" 1523", 0.001d0,  660.d0,   0.d0), &
   ClassKAB(" 1527", 0.001d0, 1600.d0,   0.d0), &
   ClassKAB(" 1521", 0.001d0, 1550.d0,   0.d0)  /)
contains
FUNCTION GetKAB(classIn) RESULT(props)
   IMPLICIT NONE
   CHARACTER(LEN=5), INTENT(IN) :: classIn
   TYPE(ClassKAB) :: props
   INTEGER :: i
   CHARACTER(LEN=5) :: key
   key=classIn
   DO i = 1, SIZE(classTable)
      IF ((classTable(i)%class) == key) THEN
         props = classTable(i)
         RETURN
      END IF
   END DO
   ! If not found, set sentinel values
   props%class = "NONE"
   props%K = -86.8686d0
   props%A = -86.8686d0
   props%B = -86.8686d0
END FUNCTION GetKAB
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
Subroutine RdfCalc(rdfContact,dAlpha,eta)
	USE GlobConst
	!USE EsdParms, only: esd2_k0
	DoublePrecision denom,eta,denom2,void,void2,void4,dLng,rdfContact,d2Lng,d2g,dAlpha,dg_deta,dAlph_deta,k0
	Integer iRdfOpt,iErrCode
	! Input:
	! eta = packing fraction
	! iEosOpt, bESD, bTPT cf. GlobConst
	! Output:
	! rdfContact= radial distribution function at contact
	! dAlpha=dLn(alpha)/dLn(rho)
	! Miscellaneous:
	! alpha=eta*rdf*kAD*yHB => (eta/alpha)*(dAlpha/deta) = 1+(eta/rdf)*(dRdf/deta)
	! dLng = (eta/rdf)*(dRdf/deta)
	! iRdfOpt	- option for characterizing the radial distribution funciton at contact.
	!			= 0, not specified => error
	!			= 1, ESD form
	!			= 2, Carnahan-Starling form
	!			= 3, activity coefficient model form (rdf=universal constant=g(eta=0.4)
	!			= 4, ESD form, geometric association rule.
	iRdfOpt=0					!ESD non-geometric form
	if(bESD)then
		iRdfOpt=4	!ESD geometric form
	elseif(bTPT)then
		iRdfOpt=2	!CS form
	elseif(iEosOpt==6)then
		iRdfOpt=3	!activity model
	elseif(iEosOpt==19)then
		iRdfOpt=2	!LSG-MEM2 model
	endif

	if(iRdfOpt==0)then
		iErrCode=11
		if(LOUD)write(dumpUnit,*) 'Error in RdfCalc: iRdfOpt not specified'
		if(LOUD)write(dumpUnit,*) '1=ESD form, 2=CS form, 3=(rdf=1), 4=ESD+geometric association'
		return
	endif
	!alpha=eta*rdf*kAD*yHB => (eta/alpha)*(dAlpha/deta) = 1+(eta/rdf)*(dRdf/deta)
	!dLng = (eta/rdf)*(dRdf/deta) = dLng/dLneta
	k0=1.9d0
	if(iEosOpt==23)k0=1.74
	denom=1-k0*eta
	denom2=denom*denom
	void=1-eta
	void2=void*void
	void4=void2*void2
	dLng=k0*eta/denom
	if(iRdfOpt==2)dLng=eta*( 3.d0/void-1.d0/(2.d0-eta) )
	if(iRdfOpt==3)dLng= -1.d0
	rdfContact=1/denom
	if(iRdfOpt==2)rdfContact=(1.d0-eta/2.d0)/void/void2
	if(iRdfOpt==3)rdfContact=1.d0
	d2Lng=k0*eta/denom2
	d2g=d2Lng-dLng
	dAlpha=1+dLng
	dg_deta=k0/denom2
	dAlph_deta=dg_deta
	if(iRdfOpt==2)dg_deta=(2.5d0-eta)/void4
  	if(iRdfOpt==2)dAlph_deta=3.d0/void2-2.d0/((2.d0-eta)*(2.d0-eta))
	return
	END	Subroutine RdfCalc
END MODULE Assoc
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE FugiParts
	USE GlobConst, only:nmx
	DoublePrecision rLnGamRep(nmx),rLnGamAtt(nmx),rLnGamAssoc(nmx),rLnGamPolar(nmx),rLnGamFH(nmx) ! These supplement .../FugiParts/
	DoublePrecision fugRep(nmx),fugAtt(nmx),fugAssoc(nmx),fugPolar(nmx)
	DoublePrecision Zrep,Zatt,Zassoc,Zpolar,aRep,aAtt,aAssoc,aPolar,uRep,uAtt,uAssoc,uPolar
END MODULE FugiParts
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE CritParmsDb
	Integer ndb
	Parameter (ndb=3000)
	character*30, SAVE:: NAMED(ndb)	!LoadCrit() loads ParmsCrit database.
	character*5, SAVE:: classDb(ndb)
	character*11, SAVE:: formDb(ndb)
	Integer, SAVE:: IDnum(ndb),CrIndex(99999),idCasDb(ndb),nDeckDb ! e.g. TCD(CrIndex(2)) returns Tc of ethane.
	DoublePrecision, SAVE:: TCD(ndb),PCD(ndb),ACEND(ndb),TbD(ndb),ZCD(ndb),solParmD(ndb),rMwD(ndb),vLiqD(ndb)
	LOGICAL isReadCrit
	! LoadCrit uses CrIndex to facilitate lookup. TcD(CrIndex(idDippr))=Tc. TCD(ndb)=8686. CrIndex()=ndb initially.
	! CrIndex(idDippr)=line in ParmsCrit where idDippr was found. line=[1,nCritSet]
END MODULE CritParmsDb

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE BIPs	 ! For molecular level binary interaction parameters.
	USE GlobConst, only: nmx
	integer nConverged,maxPts,nPtsBipDat
	parameter(maxPts=4999) ! this defines the max allowed # of experimental data points in a single binary system.
	DoublePrecision KIJ(nmx,nmx),KTIJ(nmx,nmx),kETAij(nmx,nmx) !usual dispersive BIPs & k^eta_ij(for speadmd)
	DoublePrecision KS0IJ(nmx,nmx),KS1IJ(nmx,nmx)              !entropic BIPs & k^eta_ij
	DoublePrecision HIJ(nmx,nmx),HTIJ(nmx,nmx) !molecular hBonding BIPs for ESD. (Spead aBipAd,aBipDa are site based.)
	DoublePrecision Lij(nmx,nmx) !covolume adjustment.  bVolMix=sum(sum(xi*xj*bij)); bij=(1-Lij)*(bi+bj)/2
	DoublePrecision xsTau(nmx,nmx),xsTauT(nmx,nmx),xsAlpha(nmx,nmx)	!this is for the PRWS/xsNRTL mixing rule.
	DoublePrecision TDAT(maxPts),PDAT(maxPts),XDAT(maxPts),YDAT(maxPts),gamDat(maxPts) !,deviate(maxPts)
	!can't include Deviate() cuz it's an argument for LmDif.
	DoublePrecision pDatMin,pDatMax
	Integer id1Dat(maxPts),id2Dat(maxPts)  ! sometimes need to indicate whether the data are for comp1 or comp2. e.g. SLE.
END MODULE BIPs

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
MODULE VpDb
	USE GlobConst, only:nmx !,dumpUnit
	IMPLICIT NONE !DoublePrecision(A-H,O-Z)
	Integer nVpDb
	PARAMETER(nVpDb=1846)
	Integer, STATIC:: IDvp(nVpDb),NUMCOEFFD(nVpDb) ,indexVpDb(9999)
	DoublePrecision, STATIC:: rMINTD(nVpDb) ,VALMIND(nVpDb) ,rMAXTD(nVpDb),VALMAXD(nVpDb),AVGDEVD(nVpDb),vpCoeffsd(nVpDb,5)
	DoublePrecision vpCoeffs(nmx,5)
END MODULE VpDb
