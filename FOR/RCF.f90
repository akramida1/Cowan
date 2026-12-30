! RCF - calculated effective operators for RCG and RCE.
!
! Second-order perturbation theory adds to each configuration C the operator
!     W = SUM_I V |I><I| V / (E_C - E_I),
! where the intermediate configurations I differ from C by the excitation of
! one or two open-shell electrons, one of them into a virtual orbital x.  The
! parts of W that have the form of parameters already present in the RCG run
! (F, G, zeta, alpha, beta, ...) are projected out and listed as shifts of
! those parameters.  The rest, mostly operators acting on three electrons,
! has no other representative in the fit.
!
! Angular parts: matrices of the R(k) between C and I, taken from RCG.
! Radial parts:  R(k) and energies, summed here over a complete set of virtual
!                orbitals (B-splines), from the orbitals of RCN (TAPE2N).
!
! Usage, in the directory of a finished RCN, RCN2 and RCG run (NOCSET > 0):
!     rcf decks          writes VRUN/ING11, the RCG input for all pairs C-I,
!                        and VLIST, the list of excitations
!     rcf run program    runs RCG (full path of the program) on it
!     rcf fold           reads TAPE2N, ING11, TAPE2E, OUTGINE and
!                        VRUN/TAPEV; writes TAPE2E.W and OUTGINE.W, to be
!                        used by RCE in place of TAPE2E and OUTGINE; TAPEW
!                        and INGW for RCG; and the report RCFOUT
!     rcf all program    the three steps together
!     rcf prior          reads ING11 and the RCEINP that RCE has just made from
!                        an OUTGINE with Hartree-Fock parameters, and writes
!                        RCEINP.P: every parameter free and scaled to its
!                        expected value, with a PRIOR block
!     rcf tune           after the fit: reads TAPE2E.W (or TAPE2E), ING11 and
!                        RCEOUT, and writes TAPEW and INGW with the smallest
!                        corrections of the LS terms that bring the levels to
!                        the measured ones, for the last run of RCG; report TUNEOUT
!
! Every configuration gets two new parameters: W3, the terms in which only one
! open shell takes part, and WX, all others.  Their values are factors: 1 is
! the calculated operator.
!
! Optional file RCFIN, one instruction per line:
!     SCALE 0.6              factor of all excitations
!     SCALE 1.1 3d -> s      factor of one kind, named as in RCFOUT, except that
!                            the outermost open subshell is called o; the last
!                            line that fits counts
!     ORDER 2                plain second order also for a single outer electron
!     SPLIT                  writes every excitation separately on TAPEX
!     PRIOR 0.80 0.03 F2(dd=) for rcf prior: ratio to Hartree-Fock and its
!                            standard deviation, for parameters named as in the
!                            table of subroutine prior; the last line counts
!     TUNE 100 20 600 3      for rcf tune, in cm-1: expected size of the
!                            corrections, error allowed to a level, and the
!                            deviation above which a level is not used; then
!                            the number of level errors at which a level loses
!                            half its weight (0: never)
module rcfm
  implicit none
  integer, parameter :: dp=kind(1d0), km=1801, ko=20, mc=200, ks=8
  integer, parameter :: ngl=10, nint0=75, ksp=8
  real(dp), parameter :: PICON=3.14159265358979324d0, RINFCD=109737.31568157d0  ! as in fundconst.f
  character(24), parameter :: lsym='SPDFGHIKLMNOQRTUVWXYZABC'
  type sq
     real(dp), allocatable :: a(:,:)
  end type
  type vpar
     integer :: k                              ! 1, 2: F, G of C, I;  3: R(k)
     character(8) :: name
     real(dp), allocatable :: v(:)
  end type
  type deck
     integer :: nb,np                          ! LS blocks: size, configuration, L, S
     integer, allocatable :: n(:),c(:)
     real(dp), allocatable :: l(:),s(:)
     type(vpar), allocatable :: par(:)
  end type
  type channel
     ! virtual orbitals of one excitation, reduced to the few combinations that
     ! the integrals R(k) excite: E(C)-E(I), R(k), and interactions of x
     integer :: m=0,nq=0
     real(dp), allocatable :: d(:,:),r(:,:),v(:,:,:)
  end type
  type rcnconf
     integer :: nc, n(ko), l(ko)
     real(dp) :: w(ko), e(ko), z
     character(18) :: name
     real(dp), allocatable :: p(:,:)          ! on the integration grid
  end type
  integer :: ng, nb                           ! grid points, B-splines
  real(dp), allocatable :: r(:), wt(:), knot(:), bs(:,:), db(:,:)
  real(dp) :: xg(ngl), wgl(ngl), cint(ngl,ngl)
contains
  subroutine fail(m)
    character(*), intent(in) :: m
    write(*,'(2a)') ' RCF: ',m
    stop '(RCF: STOPPED)'
  end subroutine
  ! ---------------------------------------------------------------- numerics
  subroutine jacobi(n,a,v)
    ! eigenvalues of a symmetric matrix on its diagonal, eigenvectors in v
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n,n)
    real(dp), intent(out) :: v(n,n)
    integer :: i,j,s
    real(dp) :: t,c,q,h,off,x(n),y(n),tot
    v=0; do i=1,n; v(i,i)=1; end do
    tot=sum(a*a)
    do s=1,60
       off=0; do j=2,n; off=off+sum(a(1:j-1,j)**2); end do
       if(off<=1d-28*tot) exit
       do i=1,n-1; do j=i+1,n
          if(abs(a(i,j))<1d-300) cycle
          h=(a(j,j)-a(i,i))/(2*a(i,j)); t=sign(1d0,h)/(abs(h)+sqrt(1+h*h))
          c=1/sqrt(1+t*t); q=t*c
          x=a(:,i); y=a(:,j); a(:,i)=c*x-q*y; a(:,j)=q*x+c*y
          x=a(i,:); y=a(j,:); a(i,:)=c*x-q*y; a(j,:)=q*x+c*y
          x=v(:,i); y=v(:,j); v(:,i)=c*x-q*y; v(:,j)=q*x+c*y
       end do; end do
    end do
  end subroutine
  subroutine grid(rmax)
    real(dp), intent(in) :: rmax
    integer :: i,j,m,k
    real(dp) :: p0,p1,p2,x,dx,pint(0:ngl),h
    do i=1,ngl                                 ! Gauss-Legendre points
       x=cos(PICON*(i-0.25d0)/(ngl+0.5d0))
       do j=1,50
          p0=1; p1=x
          do k=2,ngl; p2=((2*k-1)*x*p1-(k-1)*p0)/k; p0=p1; p1=p2; end do
          dx=p1/(ngl*(x*p1-p0)/(x*x-1)); x=x-dx; if(abs(dx)<1d-15) exit
       end do
       xg(ngl+1-i)=x
       p0=1; p1=x; do k=2,ngl; p2=((2*k-1)*x*p1-(k-1)*p0)/k; p0=p1; p1=p2; end do
       wgl(ngl+1-i)=2*(1-x*x)/(ngl*p0)**2
    end do
    cint=0                                     ! integral from -1 to xg(i) of the
    do i=1,ngl                                 ! interpolant through the points
       pint(0)=1; pint(1)=xg(i)
       do k=2,ngl; pint(k)=((2*k-1)*xg(i)*pint(k-1)-(k-1)*pint(k-2))/k; end do
       do j=1,ngl
          p0=1; p1=xg(j); h=0.5d0*wgl(j)*(xg(i)+1)
          h=h+0.5d0*wgl(j)*xg(j)*(pint(2)-pint(0))
          do k=2,ngl-1
             p2=((2*k-1)*xg(j)*p1-(k-1)*p0)/k; p0=p1; p1=p2
             h=h+0.5d0*wgl(j)*p1*(pint(k+1)-pint(k-1))
          end do
          cint(i,j)=h
       end do
    end do
    ng=ngl*(nint0-1+1); allocate(knot(2*(ksp-1)+nint0+1))
    m=nint0+1
    knot(1:ksp)=0
    do i=0,nint0-1; knot(ksp+1+i)=1d-3*(rmax/1d-3)**(dble(i)/(nint0-1)); end do
    knot(ksp+nint0:)=rmax
    ng=ngl*nint0; allocate(r(ng),wt(ng))
    do i=1,nint0; do j=1,ngl
       h=(knot(ksp+i)-knot(ksp+i-1))/2
       r((i-1)*ngl+j)=knot(ksp+i-1)+h*(1+xg(j)); wt((i-1)*ngl+j)=h*wgl(j)
    end do; end do
    call splines
  end subroutine
  subroutine splines
    integer :: i,j,k,iv,nt
    real(dp) :: b(-ksp:ksp+1,0:ksp),x,a,c,d1,d2
    nt=size(knot); nb=nt-ksp-2                 ! first and last spline dropped
    allocate(bs(nb,ng),db(nb,ng)); bs=0; db=0
    do i=1,ng
       iv=ksp+(i-1)/ngl; x=r(i); b=0; b(0,1)=1   ! knot(iv)<=x<knot(iv+1)
       do k=2,ksp
          do j=-(k-1),0
             a=0; c=0; d1=knot(iv+j+k-1)-knot(iv+j); d2=knot(iv+j+k)-knot(iv+j+1)
             if(d1>0) a=(x-knot(iv+j))/d1*b(j,k-1)
             if(d2>0) c=(knot(iv+j+k)-x)/d2*b(j+1,k-1)
             b(j,k)=a+c
          end do
       end do
       do j=-(ksp-1),0
          k=iv+j-1; if(k<1.or.k>nb) cycle
          d1=knot(iv+j+ksp-1)-knot(iv+j); d2=knot(iv+j+ksp)-knot(iv+j+1); a=0; c=0
          if(d1>0) a=b(j,ksp-1)/d1
          if(d2>0) c=b(j+1,ksp-1)/d2
          bs(k,i)=b(j,ksp); db(k,i)=(ksp-1)*(a-c)
       end do
    end do
  end subroutine
  subroutine cumul(f,g,t)
    ! g(r) = integral of f from 0 to r;  t = integral over all r
    real(dp), intent(in) :: f(ng)
    real(dp), intent(out) :: g(ng),t
    integer :: i,a
    real(dp) :: h
    t=0
    do i=1,nint0
       a=(i-1)*ngl; h=(knot(ksp+i)-knot(ksp+i-1))/2
       g(a+1:a+ngl)=t+h*matmul(cint,f(a+1:a+ngl)); t=t+h*dot_product(wgl,f(a+1:a+ngl))
    end do
  end subroutine
  function yk(k,f) result(y)
    integer, intent(in) :: k
    real(dp), intent(in) :: f(ng)
    real(dp) :: y(ng),a(ng),b(ng),ta,tb
    call cumul(f*r**k,a,ta); call cumul(f*r**(-k-1),b,tb)
    y=a*r**(-k-1)+(tb-b)*r**k
  end function
  subroutine interp(n,x,y,f)
    ! natural cubic spline through (x,y), evaluated on the grid; 0 beyond x(n)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n),y(n)
    real(dp), intent(out) :: f(ng)
    real(dp) :: m(n),u(n),s,p,h,a,b
    integer :: i,j
    m(1)=0; u(1)=0
    do i=2,n-1
       s=(x(i)-x(i-1))/(x(i+1)-x(i-1)); p=s*m(i-1)+2; m(i)=(s-1)/p
       u(i)=(6*((y(i+1)-y(i))/(x(i+1)-x(i))-(y(i)-y(i-1))/(x(i)-x(i-1))) &
            /(x(i+1)-x(i-1))-s*u(i-1))/p
    end do
    m(n)=0; do i=n-1,1,-1; m(i)=m(i)*m(i+1)+u(i); end do
    j=1; f=0
    do i=1,ng
       if(r(i)>x(n)) exit
       do while(j<n-1); if(x(j+1)>=r(i)) exit; j=j+1; end do
       h=x(j+1)-x(j); a=(x(j+1)-r(i))/h; b=(r(i)-x(j))/h
       f(i)=a*y(j)+b*y(j+1)+((a**3-a)*m(j)+(b**3-b)*m(j+1))*h*h/6
    end do
  end subroutine
  ! ---------------------------------------------------------------- files
  subroutine readrcn(c,nconf)
    type(rcnconf), intent(out) :: c(mc)
    integer, intent(out) :: nconf
    integer :: n(ko),l(ko),ncs,ncf,iz,ion,irel,mesh,idb,kut,npar,nnlz(ko),nkkk(ko),npnl,i,j,ios
    real(dp) :: w(ko),v(50),z,hx,cc,exf,cor,e(ko),e8,x(km),ru(km),p(km,ko),s
    character(6) :: cf(3)
    character(8) :: nlb(ko)
    open(2,file='TAPE2N',status='old',form='unformatted'); nconf=0
    do
       read(2,iostat=ios) n,l,w,ncs,v,cf,ncf,iz,z,ion,irel,hx,mesh,cc,idb,exf,cor,kut,npar, &
            nlb,nnlz,nkkk,e,e8,npnl,x,ru,((p(i,j),i=1,km),j=1,min(npnl,ko))
       if(ios/=0) exit
       nconf=nconf+1; if(nconf>mc) call fail('too many configurations in TAPE2N')
       associate(q=>c(nconf))
         q%nc=ncs; q%n=n; q%l=l; q%w=w; q%e=e; q%z=z; q%name=cf(1)//cf(2)//cf(3)
         allocate(q%p(ng,ncs)); if(npnl<ncs) call fail('TAPE2N lacks core orbitals')
         do i=1,ncs
            call interp(mesh,x,p(1,i+npnl-ncs),q%p(1,i))
            s=sqrt(sum(wt*q%p(:,i)**2)); q%p(:,i)=q%p(:,i)/s
         end do
       end associate
    end do
    close(2)
  end subroutine
  subroutine unpk(iu,n,a)
    ! packed matrix of TAPE2E; symmetric ones hold one triangle only
    integer, intent(in) :: iu,n
    real(dp), intent(out) :: a(n,n)
    character(12), allocatable :: b(:)
    integer :: m,k
    integer(2) :: ij(2)
    real(dp) :: x
    read(iu) m; backspace(iu); allocate(b(m)); read(iu) m,b; a=0
    do k=1,m
       x=transfer(b(k)(1:8),x); ij=transfer(b(k)(9:12),ij); a(ij(1),ij(2))=x
    end do
  end subroutine
  subroutine pksym(iu,n,a)
    integer, intent(in) :: iu,n
    real(dp), intent(in) :: a(n,n)
    character(12), allocatable :: b(:)
    integer :: m,i,j
    integer(2) :: ij(2)
    m=0; do j=1,n; m=m+count(a(j:n,j)/=0); end do
    allocate(b(max(m,1))); m=0
    do j=1,n; do i=j,n
       if(a(i,j)==0) cycle
       m=m+1; ij=[int(i,2),int(j,2)]; b(m)(1:8)=transfer(a(i,j),b(m)(1:8)); b(m)(9:12)=transfer(ij,b(m)(9:12))
    end do; end do
    if(m==0) then
       m=1; ij=1_2; b(1)(1:8)=transfer(0d0,b(1)(1:8)); b(1)(9:12)=transfer(ij,b(1)(9:12))
    end if
    write(iu) m,b(1:m)
  end subroutine
  integer function lof(ch)
    character(1), intent(in) :: ch
    lof=index(lsym,ch)-1
  end function
  subroutine readcards(nset,nc,ls,occ,name)
    ! configuration cards of ING11, both parities
    integer, intent(out) :: nset,nc(2),ls(ks,mc),occ(ks,mc)
    character(18), intent(out) :: name(mc)
    character(80) :: s
    integer :: i,j,n(2)
    open(10,file='ING11',status='old'); read(10,'(a)') s
    read(s(11:20),'(i1,i2,2x,i1,i2)') n(1),nc(1),n(2),nc(2)
    if(n(2)==0) nc(2)=0
    nset=1; if(nc(2)>0) nset=2
    if(index(s(11:20),'*')>0) call fail('NSCONF in columns 93-104 is not supported')
    if(sum(nc)>mc) call fail('too many configurations')
    do i=1,sum(nc)
       read(10,'(a)') s; name(i)=s(41:58)
       do j=1,ks
          ls(j,i)=lof(s(5*j-4:5*j-4)); read(s(5*j-3:5*j-2),'(i2)') occ(j,i)
          if(s(5*j-4:5*j-4)==' ') then; ls(j,i)=0; occ(j,i)=0; end if
       end do
    end do
    close(10)
  end subroutine
  subroutine compress(ls,occ,m,l,o)
    ! occupied subshells only
    integer, intent(in) :: ls(ks),occ(ks)
    integer, intent(out) :: m,l(ks),o(ks)
    integer :: j
    m=0; l=0; o=0
    do j=1,ks
       if(occ(j)==0) cycle
       m=m+1; l(m)=ls(j); o(m)=occ(j)
    end do
  end subroutine
  ! ---------------------------------------------------------------- decks
  subroutine decks(nd)
    integer, intent(out) :: nd
    integer :: nset,nc(2),ls(ks,mc),occ(ks,mc),i,ia,ib,ic,a,b,c,lx,q(ks),na,open(ks),lmx,m,l(ks),o(ks),j,nk
    character(18) :: name(mc)
    character(60), allocatable :: key(:)
    allocate(key(9999))
    call readcards(nset,nc,ls,occ,name)
    open(30,file='VLIST',status='replace'); nd=0; nk=0
    call execute_command_line('mkdir VRUN 2>'//devnull()); call copycfg
    open(31,file='VRUN/ING11',status='replace')
    do i=1,sum(nc)
       call compress(ls(:,i),occ(:,i),m,l,o)
       if(m+1>ks) call fail('no free subshell for the virtual electron')
       na=0
       do j=1,m
          if(o(j)<4*l(j)+2) then; na=na+1; open(na)=j; end if
       end do
       lmx=0; do j=1,na; lmx=max(lmx,l(open(j))); end do
       do ia=1,na                              ! a -> x
          a=open(ia); q=o; q(a)=q(a)-1
          do lx=mod(l(a),2),min(l(a)+2*lmx,5),2
             if(l(a)<2.and.lx>l(a)+2) cycle
             call one(a,0,0,lx)
          end do
       end do
       do ia=1,na; do ic=1,na                  ! a -> c, both open
          a=open(ia); c=open(ic)
          if(a==c.or.l(a)/=l(c).or.l(c)>=4) cycle
          q=o; q(a)=q(a)-1; q(c)=q(c)+1; call one(a,0,0,-c)
       end do; end do
       do ic=1,na; do ia=1,na; do ib=ia,na     ! a b -> c c
          a=open(ia); b=open(ib); c=open(ic)
          if(a==c.or.b==c.or.(a==b.and.o(a)<2)) cycle
          if(l(c)>=4.or.o(c)+2>4*l(c)+2.or.mod(l(a)+l(b),2)/=0.or..not.tri(l(a),l(c),l(b),l(c))) cycle
          q=o; q(a)=q(a)-1; q(b)=q(b)-1; q(c)=q(c)+2; call one(a,b,c,-c)
       end do; end do; end do
       do ic=1,na; do ia=1,na; do ib=ia,na     ! a b -> c x
          a=open(ia); b=open(ib); c=open(ic)
          if(l(c)>=4) cycle                    ! RCG has no usable tables for g**2
          if(a==c.or.b==c.or.(a==b.and.o(a)<2)) cycle
          q=o; q(a)=q(a)-1; q(b)=q(b)-1; q(c)=q(c)+1
          do lx=mod(l(a)+l(b)+l(c),2),min(l(a)+l(b)+l(c),6),2
             if(.not.(tri(l(a),l(c),l(b),lx).or.tri(l(b),l(c),l(a),lx))) cycle
             call one(a,b,c,lx)
          end do
       end do; end do; end do
    end do
    write(31,'(a5)') '   -1'; close(31)
    close(30); write(*,'(a,i5,a,i4,a)') ' RCF:',nk,' excitations,',nd,' RCG decks'
  contains
    logical function tri(l1,l2,l3,l4)
      integer, intent(in) :: l1,l2,l3,l4
      tri=max(abs(l1-l2),abs(l3-l4))<=min(l1+l2,l3+l4)
    end function
    subroutine one(a,b,c,lx)
      integer, intent(in) :: a,b,c,lx
      character(60) :: k
      character(80) :: s
      character(92) :: line
      integer :: j,id
      nk=nk+1; write(k,'(16i2,4i3)') l,o,a,b,c,lx
      do id=1,nd; if(key(id)==k) exit; end do
      write(30,'(6i5)') id,i,a,b,c,lx
      if(id<=nd) return
      nd=id; key(nd)=k; if(nd>9998) call fail('too many excitations')
      line='    1'; write(line(11:20),'(i1,2i2,i1,2i2)') m+1,2,-1,0,0,0
      line(51:60)=' 1000.0000'; line(73:74)='-6'; line(91:92)='20'; write(31,'(a)') trim(line)
      s=' '; do j=1,ks; s(5*j-4:5*j-2)='S 0'; end do
      s(41:58)='  '//name(i)(1:16); s(59:80)='     0.000    0.0000'
      do j=1,m; write(s(5*j-4:5*j-2),'(a1,i2)') lsym(l(j)+1:l(j)+1),o(j); end do
      write(s(5*m+1:5*m+3),'(a1,i2)') lsym(max(lx,0)+1:max(lx,0)+1),0; write(31,'(a)') s
      do j=1,m; write(s(5*j-3:5*j-2),'(i2)') q(j); end do
      if(lx>=0) write(s(5*m+2:5*m+3),'(i2)') 1
      s(41:58)='  virtual'; write(31,'(a)') s
    end subroutine
  end subroutine
  function devnull() result(s)
    character(:), allocatable :: s
    character(20) :: v
    call get_environment_variable('OS',v)
    s='/dev/null'; if(v(1:7)=='Windows') s='NUL'
  end function
  subroutine copycfg
    character(200) :: s
    integer :: ios
    open(32,file='COWAN.CFG',status='old',iostat=ios); if(ios/=0) return
    open(33,file='VRUN/COWAN.CFG',status='replace')
    do; read(32,'(a)',iostat=ios) s; if(ios/=0) exit; write(33,'(a)') trim(s); end do
    close(32); close(33)
  end subroutine
  subroutine runrcg(prog)
    character(*), intent(in) :: prog
    integer :: n
    logical :: there
    open(40,file='VRUN/TAPEV',iostat=n); if(n==0) close(40,status='delete')
    call execute_command_line('cd VRUN && "'//prog//'" > RCGLOG 2>&1',exitstat=n)
    inquire(file='VRUN/TAPEV',exist=there)
    if(n/=0.or..not.there) call fail('RCG failed; see VRUN/RCGLOG')
  end subroutine
  ! ---------------------------------------------------------------- radial sums
  subroutine virtuals(c,dw,l,nv,e,f,lab)
    ! complete set of virtual orbitals of angular momentum l in the ion whose
    ! occupations differ by dw from those of configuration c; energies in Ry.  Orthogonal to the occupied orbitals.  lab = principal quantum number.
    type(rcnconf), intent(in) :: c
    real(dp), intent(in) :: dw(ko)
    integer, intent(in) :: l
    integer, intent(out) :: nv,lab(nb)
    real(dp), intent(out) :: e(nb),f(ng,nb)
    real(dp) :: rho(ng),v(ng),h(nb,nb),o(nb,nb),u(nb,nb),y(nb,ko),big
    integer :: i,j,k,m,ix(nb)
    rho=0
    do i=1,c%nc
       rho=rho+(c%w(i)+dw(i))*c%p(:,i)**2
    end do
    v=-c%z/r+yk(0,rho)-(3*max(rho,0d0)/(4*PICON*r*r)/PICON)**(1d0/3)+l*(l+1)/2d0/r**2
    do j=1,nb; do i=1,j
       if(j-i>=ksp) then; h(i,j)=0; o(i,j)=0
       else
          h(i,j)=sum(wt*(0.5d0*db(i,:)*db(j,:)+bs(i,:)*v*bs(j,:))); o(i,j)=sum(wt*bs(i,:)*bs(j,:))
       end if
       h(j,i)=h(i,j); o(j,i)=o(i,j)
    end do; end do
    m=0
    do i=1,c%nc
       if(c%l(i)/=l.or.c%w(i)<=0) cycle
       m=m+1; y(:,m)=matmul(bs,wt*c%p(:,i))
    end do
    do j=1,nb                                  ! o = L L^T
       o(j,j)=sqrt(o(j,j)-sum(o(j,1:j-1)**2))
       do i=j+1,nb; o(i,j)=(o(i,j)-sum(o(i,1:j-1)*o(j,1:j-1)))/o(j,j); end do
    end do
    do k=1,2                                   ! h -> L^-1 h L^-T
       do i=1,nb
          h(i,:)=(h(i,:)-matmul(o(i,1:i-1),h(1:i-1,:)))/o(i,i)
       end do
       h=transpose(h)
    end do
    do k=1,m
       do i=1,nb; y(i,k)=(y(i,k)-sum(o(i,1:i-1)*y(1:i-1,k)))/o(i,i); end do
       do i=1,k-1; y(:,k)=y(:,k)-sum(y(:,k)*y(:,i))*y(:,i); end do
       y(:,k)=y(:,k)/sqrt(sum(y(:,k)**2))
    end do
    big=0; do i=1,nb; big=max(big,abs(h(i,i))); end do
    do k=1,m                                   ! occupied orbitals moved away
       h=h-spread(y(:,k),2,nb)*spread(matmul(y(:,k),h),1,nb)
       h=h-spread(matmul(h,y(:,k)),2,nb)*spread(y(:,k),1,nb)
    end do
    do k=1,m; h=h+10*big*spread(y(:,k),2,nb)*spread(y(:,k),1,nb); end do
    h=(h+transpose(h))/2; call jacobi(nb,h,u)
    ix=[(i,i=1,nb)]
    do i=2,nb                                  ! order by energy
       k=ix(i); j=i-1
       do while(j>=1); if(h(ix(j),ix(j))<=h(k,k)) exit; ix(j+1)=ix(j); j=j-1; end do
       ix(j+1)=k
    end do
    nv=nb-m; k=l
    do j=1,nv
       e(j)=2*h(ix(j),ix(j)); y(:,1)=u(:,ix(j))
       do i=nb,1,-1; y(i,1)=(y(i,1)-sum(o(i+1:nb,i)*y(i+1:nb,1)))/o(i,i); end do
       f(:,j)=matmul(y(:,1),bs)
       do
          k=k+1
          if(.not.any(c%n(1:c%nc)==k.and.c%l(1:c%nc)==l.and.c%w(1:c%nc)>0)) exit
       end do
       lab(j)=k
    end do
  end subroutine
  subroutine sums(c,col,ncol,a,b,cc,lx,np,name,cf,nconf,nq,qname,s,sv,ch,lown,dlow,low)
    ! SUM_x R_p R_q /(E_C - E_I) in cm-1; name(p) = 12kDijkl
    ! s: x a core orbital, or the configuration itself (lx<0); sv: x virtual
    ! ch: for the interactions of x with the other electrons, F and G qname
    type(rcnconf), intent(in) :: c,cf(:)
    integer, intent(in) :: col(ks),ncol,a,b,cc,lx,np,nconf,nq
    character(8), intent(in) :: name(np),qname(nq)
    type(channel), intent(out) :: ch
    real(dp), intent(out) :: s(np,np),sv(np,np),dlow,low(np)
    integer, intent(out) :: lown
    ! lown, dlow, low: n, energy denominator (cm-1) and R(k) of the nearest virtual state
    integer :: la,nv,lab(nb),i,j,k,m,ia(4,np),kk(np),x,nex,tg(np),lt
    real(dp) :: e(nb),f(ng,nb),de,rp(np),y(ng,np),g(ng),w(ko+1),fac,ref,dw(ko),rx(np,nb),dx(nb),fx(ng,nb),t(nb,np),z(np,np),u(np,np)
    real(dp), allocatable :: uu(:,:),pu(:,:)
    logical :: ex(np),hit
    do i=1,np
       read(name(i)(3:8),'(i1,1x,4i1)') kk(i),ia(:,i)
       if(name(i)(4:4)=='E') then; m=ia(3,i); ia(3,i)=ia(4,i); ia(4,i)=m; end if
       ! R(k) = integral of P1 P3 (k) P2 P4; the potential of the pair without x
       ex(i)=ia(1,i)<=ncol.and.ia(3,i)<=ncol
       if(lx<0) ex(i)=.not.(ia(2,i)==ia(4,i).and.ia(1,i)/=ia(3,i))
       if(ex(i)) then; j=ia(1,i); m=ia(3,i); else; j=ia(2,i); m=ia(4,i); end if
       if(j>ncol.or.m>ncol) call fail('unexpected parameter '//name(i))
       y(:,i)=yk(kk(i),c%p(:,col(j))*c%p(:,col(m)))
       j=merge(ia(2,i),ia(1,i),ex(i)); m=merge(ia(4,i),ia(3,i),ex(i))
       tg(i)=m; lt=lx; if(lx<0) lt=c%l(col(m))  ! j -> m, usually j -> x
       y(:,i)=y(:,i)*c%p(:,col(j))
       if(kk(i)==0.and.j/=tg(i).and.c%l(col(j))==lt) then
          ! one-electron excitation j -> x in the field of electron m: the direct
          ! part is balanced by the one-electron integral, and so is the average
          ! exchange (Brillouin; option BRILL of RCN2)
          m=merge(ia(1,i),ia(2,i),ex(i)); k=merge(ia(3,i),ia(4,i),ex(i))
          if(m==k) then
             y(:,i)=0; la=c%l(col(m)); fac=0.5d0; if(m==j) fac=(2*la+1d0)/(4*la+1)
             do k=abs(la-lt),la+lt,2
                if(m==j.and.k==0) cycle
                y(:,i)=y(:,i)+fac*c3sq(la,k,lt)*yk(k,c%p(:,col(j))*c%p(:,col(m)))*c%p(:,col(m))
             end do
          end if
       end if
       y(:,i)=y(:,i)*wt*2*RINFCD
    end do
    ! occupations w, and the energy of the excited ion without x relative to C,
    ! with average interactions (orbital energies alone would lack the repulsion
    ! between an added electron and its own subshell)
    dw=0; dw(col(a))=-1
    if(b>0) then; dw(col(b))=dw(col(b))-1; dw(col(cc))=dw(col(cc))+1; end if
    if(lx<0) then; dw(col(-lx))=dw(col(-lx))+1; else; call virtuals(c,dw,lx,nv,e,f,lab); end if
    ref=0
    do i=1,c%nc
       if(dw(i)==0) cycle
       ref=ref-dw(i)*c%e(i)-0.5d0*dw(i)*(dw(i)+1)*avint(c,i,i)
       do j=1,i-1; if(dw(j)/=0) ref=ref-dw(i)*dw(j)*avint(c,i,j); end do
    end do
    s=0; sv=0; ch%m=0; ch%nq=0; nex=0; lown=0; dlow=-1d30; low=0
    if(lx<0) then                              ! a single excited configuration
       w(1:ko)=c%w+dw; w(ko+1)=0
       do j=1,nconf; if(same(c,w,0,0,cf(j))) return; end do
       do i=1,np; rp(i)=sum(y(:,i)*c%p(:,col(tg(i)))); end do
       do j=1,np; s(:,j)=rp*rp(j)/(ref*RINFCD); end do
       lown=c%n(col(-lx)); dlow=ref*RINFCD; low=rp; return
    end if
    do x=1,nv+c%nc
       if(x<=nv) then
          g=f(:,x); de=ref-e(x)
          if(lab(x)<=12) then                  ! already one of the configurations?
             w(1:ko)=c%w+dw; w(ko+1)=1
             hit=.false.
             do j=1,nconf; hit=hit.or.same(c,w,lab(x),lx,cf(j)); end do
             if(hit) then; nex=nex+1; cycle; end if
          end if
       else                                    ! closed shells: exchange with core
          k=x-nv; if(c%l(k)/=lx.or.nint(c%w(k))/=4*lx+2) cycle
          g=c%p(:,k); de=ref-c%e(k)
       end if
       do i=1,np; rp(i)=sum(y(:,i)*g); end do
       if(x<=nv.and.abs(de)<abs(dlow)/RINFCD) then; lown=lab(x); dlow=de*RINFCD; low=rp; end if
       if(x>nv) then
          do j=1,np; s(:,j)=s(:,j)+rp*rp(j)/(de*RINFCD); end do
       else
          do j=1,np; sv(:,j)=sv(:,j)+rp*rp(j)/(de*RINFCD); end do
          ch%m=ch%m+1; rx(:,ch%m)=rp; dx(ch%m)=de*RINFCD; fx(:,ch%m)=g
       end if
    end do
    if(ch%m==0) return
    ! orthonormal combinations of the first-order functions R_p(x)/(E_C-E_I)
    m=ch%m
    do i=1,np; t(1:m,i)=rx(i,1:m)/dx(1:m); end do
    z=matmul(transpose(t(1:m,:)),t(1:m,:)); call jacobi(np,z,u)
    fac=0; do i=1,np; fac=max(fac,z(i,i)); end do
    k=0; do i=1,np; if(z(i,i)>1d-7*fac) k=k+1; end do
    allocate(uu(m,k),pu(ng,k)); k=0
    do i=1,np
       if(z(i,i)<=1d-7*fac) cycle
       k=k+1; uu(:,k)=matmul(t(1:m,:),u(:,i)); do j=1,k-1; uu(:,k)=uu(:,k)-sum(uu(:,k)*uu(:,j))*uu(:,j); end do
       uu(:,k)=uu(:,k)/sqrt(sum(uu(:,k)**2)); pu(:,k)=matmul(fx(:,1:m),uu(:,k))
    end do
    allocate(ch%d(k,k),ch%r(np,k),ch%v(k,k,nq)); ch%m=k; ch%nq=nq
    ch%r=matmul(rx(:,1:m),uu)
    do i=1,k; do j=1,k; ch%d(i,j)=sum(uu(:,i)*dx(1:m)*uu(:,j)); end do; end do
    do x=1,nq                                  ! F or G of x with subshell j
       read(qname(x)(2:5),'(i1,1x,i1,i1)') la,j,m
       if(m/=ncol+1.or.j>ncol) call fail('unexpected parameter '//qname(x))
       do i=1,k
          if(qname(x)(1:1)=='F') then; g=yk(la,c%p(:,col(j))**2)*pu(:,i)
          else; g=yk(la,c%p(:,col(j))*pu(:,i))*c%p(:,col(j)); end if
          do m=1,k; ch%v(m,i,x)=2*RINFCD*sum(wt*g*pu(:,m)); end do
       end do
    end do
  end subroutine
  subroutine resolvent(n,m,np,h,b,w)
    ! w = b h^-1 b^T with -h positive definite;  b(np,n)
    integer, intent(in) :: n,np
    integer, intent(out) :: m                  ! 0: not positive definite
    real(dp), intent(inout) :: h(n,n),b(np,n)
    real(dp), intent(out) :: w(np,np)
    integer :: i,j
    h=-h; m=1
    do j=1,n
       if(j>1) h(j:n,j)=h(j:n,j)-matmul(h(j:n,1:j-1),h(j,1:j-1))
       if(h(j,j)<=0) then; m=0; w=0; return; end if
       h(j:n,j)=h(j:n,j)/sqrt(h(j,j))
    end do
    do j=1,n
       if(j>1) b(:,j)=b(:,j)-matmul(b(:,1:j-1),h(j,1:j-1))
       b(:,j)=b(:,j)/h(j,j)
    end do
    w=-matmul(b,transpose(b))
  end subroutine
  real(dp) function avint(c,i,j)
    ! average interaction (Ry) of an electron in subshell i with one in j
    type(rcnconf), intent(in) :: c
    integer, intent(in) :: i,j
    integer :: k,a,b
    a=c%l(i); b=c%l(j)
    avint=sum(wt*yk(0,c%p(:,i)**2)*c%p(:,j)**2)
    do k=abs(a-b),a+b,2
       if(i==j.and.k==0) cycle
       avint=avint-merge((2*a+1d0)/(4*a+1),0.5d0,i==j)*c3sq(a,k,b)*sum(wt*yk(k,c%p(:,i)*c%p(:,j))*c%p(:,i)*c%p(:,j))
    end do
    avint=2*avint
  end function
  real(dp) function c3sq(a,b,c)
    ! square of the 3-j symbol (a b c; 0 0 0)
    integer, intent(in) :: a,b,c
    integer :: g
    c3sq=0; if(mod(a+b+c,2)/=0.or.c<abs(a-b).or.c>a+b) return
    g=(a+b+c)/2
    c3sq=exp(log_gamma(2*(g-a)+1d0)+log_gamma(2*(g-b)+1d0)+log_gamma(2*(g-c)+1d0)-log_gamma(2*g+2d0) &
         +2*(log_gamma(g+1d0)-log_gamma(g-a+1d0)-log_gamma(g-b+1d0)-log_gamma(g-c+1d0)))
  end function
  logical function same(c,w,n,l,d)
    ! configuration c with occupations w plus an electron nl, equal to d?
    type(rcnconf), intent(in) :: c,d
    real(dp), intent(in) :: w(ko+1)
    integer, intent(in) :: n,l
    integer :: i,j,m
    real(dp) :: t
    same=.false.; m=0
    do i=1,c%nc
       if(nint(w(i))==0) cycle
       t=0; do j=1,d%nc; if(d%n(j)==c%n(i).and.d%l(j)==c%l(i)) t=d%w(j); end do
       if(nint(t)/=nint(w(i))) return
       m=m+nint(w(i))
    end do
    if(n>0) then
       t=0; do j=1,d%nc; if(d%n(j)==n.and.d%l(j)==l) t=d%w(j); end do
       if(nint(t)/=1) return
       m=m+1
    end if
    same=m==nint(sum(d%w(1:d%nc)))
  end function
  ! ---------------------------------------------------------------- folding
  subroutine readv(d)
    ! matrices of one deck from TAPEV
    type(deck), intent(out) :: d
    integer :: nc,i,np,kp,k,i1,j1,j2,nop,ios
    character(8) :: aa
    real(dp) :: cv
    read(13,iostat=ios) nc,d%nb; if(ios/=0) call fail('TAPEV and VLIST do not agree'); backspace(13)
    allocate(d%n(d%nb),d%c(d%nb),d%l(d%nb),d%s(d%nb),d%par(400))
    read(13) nc,d%nb,(d%n(i),d%c(i),d%l(i),d%s(i),i=1,d%nb)
    d%np=0
    do
       read(13) np,kp,k,i1,j1,aa,cv,j2,nop; if(np==-7) exit
       backspace(13); d%np=d%np+1; if(d%np>400) call fail('too many parameters in TAPEV')
       associate(q=>d%par(d%np)); q%k=j2; if(kp==-2) q%k=3; q%name=aa; allocate(q%v(nop))
         read(13) np,kp,k,i1,j1,aa,cv,j2,nop,q%v; end associate
    end do
  end subroutine
  subroutine setnames(iu,nset,nj,n1,npar,j1x,name,nhead)
    ! position iu (an OUTGINE) after the parameter names
    integer, intent(in) :: iu,nset,nj,n1,npar,j1x
    integer, intent(out) :: nhead
    character(10), intent(out) :: name(npar)
    character(80) :: s
    integer :: i
    nhead=3+j1x/7
    do i=1,nhead; read(iu,'(a)') s; end do
    read(iu,'(7a10)') name
  end subroutine
  subroutine fold
    type(rcnconf), allocatable :: cf(:)
    type(sq), allocatable :: own(:,:),w(:,:),cp(:),rs(:),rl(:),rv(:),av(:),wls(:,:),wex(:,:)
    type(deck), allocatable, target :: dk(:)
    type(channel), allocatable :: ch(:)
    real(dp), allocatable :: hh(:,:),bb(:,:)
    logical, allocatable :: lx(:)
    integer :: nq,mx,ni,nbad
    logical :: resum,split
    integer :: nsc
    real(dp) :: tr1
    real(dp) :: scv(100)
    character(24) :: scn(100)
    real(dp), allocatable :: sc(:)
    integer, allocatable :: bn(:)
    real(dp), allocatable :: bl(:),bs2(:)
    integer, allocatable :: lown(:)
    real(dp), allocatable :: dlow(:)
    integer :: mb
    logical :: first
    integer :: nconf,nset,nc(2),ls(ks,mc),occ(ks,mc),nl,iset,i,j,k,m,ios,npar,nscr,j1x,ncd,i1,i2,n,ic,ip,jp,nj
    integer :: v(6),nv,vl(6,9999),ncol,l(ks),o(ks),col(ks),c0,g,npar2,p1,np,mm,ntot,nh,na
    integer, allocatable :: npj(:,:),npj2(:,:),st(:,:),nst(:,:),ncfg(:),nls(:)
    character(18) :: name(mc)
    character(8) :: sj
    character(8), allocatable :: sjs(:)
    character(10), allocatable :: yid(:,:)
    character(10), allocatable :: pn(:),pn2(:),pv(:)
    character(80) :: line
    real(dp), allocatable :: a(:,:),b(:,:),ww(:,:),gm(:,:),rh(:,:),shift(:,:)
    real(dp) :: wj,t,rms(2,2),ntr
    logical, allocatable :: one(:)
    call readcards(nset,nc,ls,occ,name)
    call grid(70d0); allocate(cf(mc)); call readrcn(cf,nconf)
    open(30,file='VLIST',status='old'); nl=0
    do; read(30,*,iostat=ios) v; if(ios/=0) exit; nl=nl+1; vl(:,nl)=v; end do; close(30)
    open(12,file='TAPE2E',status='old',form='unformatted'); open(11,file='OUTGINE',status='old')
    open(22,file='TAPE2E.W',status='replace',form='unformatted'); open(21,file='OUTGINE.W',status='replace')
    open(23,file='TAPEW',status='replace',form='unformatted'); open(24,file='INGW',status='replace')
    open(9,file='RCFOUT',status='replace')
    write(24,'(a)') '  SET CONF  W3        WX'
    nv=maxval(vl(1,1:nl)); allocate(dk(nv),rs(nl),rl(nl),rv(nl),ch(nl),sc(nl),lown(nl),dlow(nl))
    open(13,file='VRUN/TAPEV',status='old',form='unformatted'); do i=1,nv; call readv(dk(i)); end do; close(13)
    call options; nbad=0
    if(split) open(25,file='TAPEX',status='replace',form='unformatted')
    c0=0
    do iset=1,nset
       ! ------------------------------------------------ the run to be extended
       read(12) ncd,nscr,npar,j1x; backspace(12)
       if(j1x/=nc(iset)) call fail('ING11 and TAPE2E do not agree')
       allocate(npj(j1x,j1x),st(j1x,nscr),nst(j1x,nscr),nls(nscr),sjs(nscr),pn(npar),pv(npar))
       npj=0; read(12) ncd,nscr,npar,j1x,((npj(i,j),j=i,j1x),i=1,j1x)
       ntot=0; do i=1,j1x; ntot=ntot+npj(i,i)-1; end do
       allocate(own(max(ntot,1),nscr),w(2*j1x,nscr))
       n=0
       do nj=1,nscr
          read(12) i1,i2,sj,m; backspace(12); allocate(ncfg(m)); read(12) i1,i2,sj,m,ncfg
          nls(nj)=m; sjs(nj)=sj; read(12); allocate(a(m,m))
          do ic=1,j1x
             nst(ic,nj)=count(ncfg==ic); st(ic,nj)=0
             if(nst(ic,nj)>0) st(ic,nj)=findloc(ncfg,ic,1)-1
             if(nst(ic,nj)>0) then
                if(any(ncfg(st(ic,nj)+1:st(ic,nj)+nst(ic,nj))/=ic)) call fail('configurations are not in order')
             end if
          end do
          ip=0
          do ic=1,j1x; do k=2,npj(ic,ic)
             ip=ip+1; call unpk(12,m,a); i=st(ic,nj); j=nst(ic,nj)
             allocate(own(ip,nj)%a(j,j)); own(ip,nj)%a=a(i+1:i+j,i+1:i+j)
             own(ip,nj)%a=own(ip,nj)%a+transpose(own(ip,nj)%a); do g=1,j; own(ip,nj)%a(g,g)=own(ip,nj)%a(g,g)/2; end do
          end do; end do
          do k=ip+1,npar-j1x+1; read(12); end do
          do ic=1,j1x; do k=1,2
             allocate(w(2*ic-2+k,nj)%a(nst(ic,nj),nst(ic,nj))); w(2*ic-2+k,nj)%a=0
          end do; end do
          deallocate(ncfg,a)
       end do
       call findset(iset); call setnames(11,iset,nscr,0,npar,j1x,pn,nh)
       ! ------------------------------------------------ sum over excitations
       write(9,'(/a,i2)') ' CONFIGURATION SET',iset
       ip=0
       do ic=1,j1x
          g=0
          do i=1,nconf
             if(adjustl(cf(i)%name)==adjustl(name(c0+ic))) g=i
          end do
          if(g==0) call fail('TAPE2N has no configuration '//name(c0+ic))
          call compress(ls(:,c0+ic),occ(:,c0+ic),ncol,l,o); k=cf(g)%nc
          do j=ncol,1,-1
             do while(k>0); if(cf(g)%l(k)==l(j).and.nint(cf(g)%w(k))==o(j)) exit; k=k-1; end do
             if(k==0) call fail('occupations in TAPE2N differ for '//name(c0+ic))
             col(j)=k; k=k-1
          end do
          m=0
          !$omp parallel do schedule(dynamic,1) private(i,j)
          do nv=1,nl
             if(vl(2,nv)/=c0+ic) cycle
             associate(d=>dk(vl(1,nv)))
               j=0; do i=1,d%np; if(d%par(i)%k==3) j=j+1; end do
               if(allocated(rs(nv)%a)) deallocate(rs(nv)%a)
               if(allocated(rl(nv)%a)) deallocate(rl(nv)%a)
               if(allocated(rv(nv)%a)) deallocate(rv(nv)%a)
               allocate(rv(nv)%a(j,j)); allocate(rs(nv)%a(j,j),rl(nv)%a(j,1)); if(j==0) cycle
               sc(nv)=scaleof(exname(nv,.true.))
               call sums(cf(g),col,ncol,vl(3,nv),vl(4,nv),vl(5,nv),vl(6,nv),j, &
                    pack(d%par(1:d%np)%name,d%par(1:d%np)%k==3),cf,nconf,count(isx(d,ncol)),pack(d%par(1:d%np)%name,isx(d,ncol)),rs(nv)%a,rv(nv)%a,ch(nv),lown(nv),dlow(nv),rl(nv)%a)
               rs(nv)%a=rs(nv)%a/1000; rv(nv)%a=rv(nv)%a/1000
               if(ch(nv)%m>0) then; ch(nv)%d=ch(nv)%d/1000; ch(nv)%r=ch(nv)%r/1000; ch(nv)%v=ch(nv)%v/1000; end if
             end associate
          end do
          first=.true.
          do nv=1,nl
             if(vl(2,nv)/=c0+ic) cycle
             associate(d=>dk(vl(1,nv)))
               np=size(rs(nv)%a,1); p1=d%np-np; lx=isx(d,ncol); nq=count(lx)
               if(first) then                  ! LS blocks of the configuration
                  mb=count(d%c==1); allocate(wls(mb,2),bn(mb),bl(mb),bs2(mb))
                  bn=pack(d%n,d%c==1); bl=pack(d%l,d%c==1); bs2=pack(d%s,d%c==1); first=.false.
                  do i=1,mb; do k=1,2; allocate(wls(i,k)%a(bn(i),bn(i))); wls(i,k)%a=0; end do; end do
                  allocate(wex(mb,nl))
                  do i=1,count(d%par(1:d%np)%k==1)  ! same states, same phases?
                     do jp=1,npj(ic,ic)-1
                        if(squeeze(pn(sum1(npj,ic)+1+jp),occ(:,c0+ic))/=d%par(i)%name) cycle
                        m=m+1; call compare(d%par(i)%v,jp)
                     end do
                  end do
                  if(m==0) call fail('no common parameter to check the states of '//name(c0+ic))
               else if(any(pack(d%n,d%c==1)/=bn)) then; call fail('LS blocks differ between decks')
               end if
               if(np==0) cycle
               allocate(one(np),cp(np))
               do i=1,np                       ! only one open shell and x?
                  one(i)=.true.; mm=0
                  do j=5,8; read(d%par(p1+i)%name(j:j),'(i1)') k; if(k>ncol) cycle
                     if(mm==0) mm=k
                     one(i)=one(i).and.k==mm; end do
               end do
               do i=1,mb; allocate(wex(i,nv)%a(bn(i),bn(i))); wex(i,nv)%a=0; end do
               n=0
               do j=1,d%nb                     ! blocks of the excited configuration
                  if(d%c(j)/=2) cycle
                  do i=1,mb
                     if(bl(i)/=d%l(j).or.bs2(i)/=d%s(j)) cycle
                     k=bn(i)*d%n(j)
                     do i1=1,np; cp(i1)%a=reshape(d%par(p1+i1)%v(n+1:n+k),[bn(i),d%n(j)]); end do
                     n=n+k; allocate(b(bn(i),d%n(j)))
                     do i2=1,2; do jp=1,np
                        b=0; if(i2==2.and..not.any(.not.(one.and.one(jp)))) cycle
                        do i1=1,np
                           if((one(i1).and.one(jp)).neqv.(i2==1)) cycle
                           b=b+(rs(nv)%a(i1,jp)+rv(nv)%a(i1,jp))*cp(i1)%a
                        end do
                        ww=sc(nv)*matmul(b,transpose(cp(jp)%a)); wls(i,i2)%a=wls(i,i2)%a+ww; wex(i,nv)%a=wex(i,nv)%a+ww
                     end do; end do
                     deallocate(b); mx=ch(nv)%m
                     if(mx==0.or..not.resum.or.nq==0) cycle
                     ! only for a single outer electron -> x: when a core-like subshell is
                     ! ionised, its own interactions change by as much and are not included
                     if(vl(4,nv)/=0.or.o(vl(3,nv))/=1) cycle
                     ! replace the second-order virtual part by b (E_C - E_I - V)^-1 b^T
                     ni=d%n(j); allocate(hh(ni*mx,ni*mx),bb(bn(i),ni*mx)); hh=0; bb=0
                     do i1=1,mx; do i2=1,mx
                        do k=1,ni; hh((i1-1)*ni+k,(i2-1)*ni+k)=ch(nv)%d(i1,i2); end do
                        do k=1,nq
                           hh((i1-1)*ni+1:i1*ni,(i2-1)*ni+1:i2*ni)=hh((i1-1)*ni+1:i1*ni,(i2-1)*ni+1:i2*ni)-ch(nv)%v(i1,i2,k)*xmat(d,k,j)
                        end do
                     end do; end do
                     do i1=1,mx; do k=1,np; bb(:,(i1-1)*ni+1:i1*ni)=bb(:,(i1-1)*ni+1:i1*ni)+ch(nv)%r(k,i1)*cp(k)%a; end do; end do
                     ww=reshape([(0d0,k=1,bn(i)**2)],[bn(i),bn(i)])
                     call resolvent(ni*mx,k,bn(i),hh,bb,ww)
                     if(k==0) then; nbad=nbad+1
                     else
                        do i1=1,np; do jp=1,np
                           ww=ww-rv(nv)%a(i1,jp)*matmul(cp(i1)%a,transpose(cp(jp)%a))
                        end do; end do
                        ww=sc(nv)*ww; wls(i,2)%a=wls(i,2)%a+ww; wex(i,nv)%a=wex(i,nv)%a+ww
                     end if
                     deallocate(hh,bb)
                  end do
               end do
               do i=1,np; if(size(d%par(p1+i)%v)/=n) call fail('length of an R(k) matrix in TAPEV'); end do
               deallocate(one,cp)
             end associate
          end do
          if(.not.first) then
             do nj=1,nscr                      ! LS blocks into J blocks
                if(nst(ic,nj)==0) cycle
                n=0; wj=(weight(sjs(nj))-1)/2
                do i=1,mb
                   if(wj<abs(bl(i)-bs2(i)).or.wj>bl(i)+bs2(i)) cycle
                   do k=1,2; w(2*ic-2+k,nj)%a(n+1:n+bn(i),n+1:n+bn(i))=wls(i,k)%a; end do
                   n=n+bn(i)
                end do
                if(n/=nst(ic,nj)) call fail('number of states differs for '//name(c0+ic))
             end do
          end if
          ! --------------------------------------------- project out what RCG has
          na=npj(ic,ic); allocate(gm(na,na),rh(na,2),shift(na,2)); gm=0; rh=0; rms=0; ntr=0
          do nj=1,nscr
             if(nst(ic,nj)==0) cycle
             wj=weight(sjs(nj)); ntr=ntr+wj*nst(ic,nj)
             do i=1,na
                do j=i,na; gm(i,j)=gm(i,j)+wj*tr(i,j,nj); gm(j,i)=gm(i,j); end do
                do k=1,2; rh(i,k)=rh(i,k)+wj*trw(i,k,nj); end do
             end do
          end do
          call lsq(na,gm,rh,shift)
          do nj=1,nscr
             if(nst(ic,nj)==0) cycle
             wj=weight(sjs(nj))
             do k=1,2
                associate(q=>w(2*ic-2+k,nj)%a)
                  rms(1,k)=rms(1,k)+wj*sum(q*q)
                  do i=1,nst(ic,nj); q(i,i)=q(i,i)-shift(1,k); end do
                  do i=2,na; q=q-shift(i,k)*own(ip+i-1,nj)%a; end do
                  q=(q+transpose(q))/2; where(abs(q)<1d-12) q=0
                  rms(2,k)=rms(2,k)+wj*sum(q*q)
                end associate
             end do
          end do
          rms=1000*sqrt(rms/ntr); i=sum1(npj,ic)
          write(9,'(/1x,a,a,2f9.1,a)') name(c0+ic),' RMS EFFECT OF W3, WX (CM-1)',rms(2,:),'  AFTER PROJECTION'
          write(9,'(a)') '   SHIFTS CONTAINED IN OTHER PARAMETERS (CM-1):  FROM W3, FROM WX'
          write(9,'(3x,a10,2f12.2)') (pn(i+k),1000*shift(k,:),k=1,na)
          write(24,'(2i5,2f10.4,3x,a)') iset,ic,1d0,1d0,name(c0+ic)
          if(.not.first) then
             write(9,'(a)') '   EXCITATIONS                      NEAREST STATE  E(C)-E(I)  RMS EFFECT (CM-1)  SCALE'
             do nv=1,nl
                if(vl(2,nv)/=c0+ic) cycle
                if(.not.allocated(wex(1,nv)%a)) cycle
                line='   '//exname(nv,.false.)
                ! strongest first-order mixing with the nearest state
                tr1=0; if(size(rl(nv)%a)>0.and.dlow(nv)/=0) tr1=maxval(abs(rl(nv)%a(:,1)))/abs(dlow(nv))
                write(9,'(a36,i8,a1,f14.0,f12.1,f9.2,a)') line,lown(nv),line(len_trim(line):len_trim(line)),dlow(nv),exrms(),sc(nv), &
                     trim(merge('  * ADD THIS CONFIGURATION TO THE RUN',repeat(' ',37),tr1>0.2d0.and.sc(nv)/=0))
             end do
             deallocate(wls,bn,bl,bs2,wex)
          end if
          deallocate(gm,rh,shift); ip=ip+na-1
       end do
       ! ------------------------------------------------ write
       rewind(12)
       if(iset==2) call skipset
       read(12) ncd,nscr,npar,j1x
       allocate(npj2(j1x,j1x)); npj2=npj; do i=1,j1x; npj2(i,i)=npj(i,i)+2; end do
       npar2=npar+2*j1x
       write(22) ncd,nscr,npar2,j1x,((npj2(i,j),j=i,j1x),i=1,j1x)
       write(23) iset,nscr,j1x
       do nj=1,nscr
          m=nls(nj); allocate(ncfg(m),yid(m,2)); read(12) i1,i2,sj,n,ncfg,yid; write(22) i1,i2,sj,n,ncfg,yid
          call copy(12,22); allocate(a(m,m)); write(23) (weight(sj)-1)/2,m
          do ic=1,j1x
             do k=2,npj(ic,ic); call copy(12,22); end do
             do k=1,2
                i=st(ic,nj); j=nst(ic,nj); a=0; a(i+1:i+j,i+1:i+j)=w(2*ic-2+k,nj)%a
                call pksym(22,m,a); call pksym(23,m,a)
             end do
          end do
          n=0; do i=1,j1x; do j=i+1,j1x; n=n+npj(i,j); end do; end do
          do k=1,n+1; call copy(12,22); end do
          deallocate(ncfg,yid,a)
       end do
       allocate(pn2(npar2)); call putpar(pn,pn2,'W3        ','WX        ')
       call findset(iset)
       do i=1,3+j1x/7; read(11,'(a)') line; write(21,'(a)') trim(line); end do
       read(11,'(7a10)') pn; write(21,'(7a10)') pn2
       do nj=1,nscr; do i=1,2*((nls(nj)+6)/7); read(11,'(a)') line; write(21,'(a)') trim(line); end do; end do
       read(11,'(7a10)') pv; call putpar(pv,pn2,'      -100','      -100'); write(21,'(7a10)') pn2
       read(11,'(7a10)') pv; call putpar(pv,pn2,'    0.0000','    0.0000'); write(21,'(7a10)') pn2
       read(11,'(7a10)') pv; call putpar(pv,pn2,'    1.0000','    1.0000'); write(21,'(7a10)') pn2
       do i=1,2; read(11,'(a)') line; write(21,'(a)') trim(line); end do
       deallocate(npj,npj2,st,nst,nls,sjs,pn,pn2,pv,own,w)
       c0=c0+j1x
    end do
    close(12); close(22); close(11); close(21); close(23); close(24); close(9)
    write(*,'(a)') ' RCF: TAPE2E.W, OUTGINE.W, TAPEW, INGW AND RCFOUT WRITTEN'
  contains
    subroutine options
      ! optional file RCFIN: ORDER 2, SPLIT, SCALE factor [excitation]
      character(80) :: q
      integer :: ios
      resum=.true.; split=.false.; nsc=0
      open(14,file='RCFIN',status='old',iostat=ios); if(ios/=0) return
      do
         read(14,'(a)',iostat=ios) q; if(ios/=0) exit
         q=adjustl(q)
         if(q==' '.or.q(1:1)=='!') then; cycle
         else if(q(1:7)=='ORDER 2') then; resum=.false.
         else if(q(1:5)=='SPLIT') then; split=.true.
         else if(q(1:6)=='SCALE ') then
            nsc=nsc+1; if(nsc>100) call fail('too many SCALE lines in RCFIN')
            q=adjustl(q(7:)); read(q,*,iostat=ios) scv(nsc); if(ios/=0) call fail('SCALE line of RCFIN: '//q)
            scn(nsc)=adjustl(q(index(q,' '):))
         else if(q(1:6)=='PRIOR '.or.q(1:5)=='TUNE ') then; cycle
         else; call fail('unknown line in RCFIN: '//q)
         end if
      end do
      close(14)
    end subroutine
    real(dp) function scaleof(q)
      ! last fitting SCALE line; one without excitation is for all
      character(*), intent(in) :: q
      integer :: i
      scaleof=1
      do i=1,nsc; if(scn(i)==' '.or.scn(i)==q) scaleof=scv(i); end do
    end function
    function exname(nv,general) result(q)
      ! excitation nv, such as 3d 4p -> 4s f; general: o for the outermost electron
      integer, intent(in) :: nv
      logical, intent(in) :: general
      character(24) :: q
      integer :: k
      q=shell(vl(3,nv),general); if(vl(4,nv)>0) q=trim(q)//' '//shell(vl(4,nv),general)
      q=trim(q)//' ->'; if(vl(5,nv)>0) q=trim(q)//' '//shell(vl(5,nv),general)
      k=vl(6,nv); if(k<0) k=cf(g)%l(col(-k)); q=trim(q)//' '//achar(iachar(lsym(k+1:k+1))+32)
    end function
    function shell(j,general) result(t)
      integer, intent(in) :: j
      logical, intent(in) :: general
      character(4) :: t
      t=nlname(col(j)); if(general.and.j==ncol.and.ncol>1) t='o'
    end function
    function isx(d,ncol) result(q)
      ! F and G of the excited configuration in which x takes part
      type(deck), intent(in) :: d
      integer, intent(in) :: ncol
      logical :: q(d%np)
      integer :: i
      do i=1,d%np
         q(i)=d%par(i)%k==2.and.d%par(i)%name(4:4)=='('.or.d%par(i)%k==2.and.d%par(i)%name(3:3)=='('
         if(q(i)) q(i)=d%par(i)%name(5:5)==achar(48+ncol+1)
      end do
    end function
    function xmat(d,iq,j) result(z)
      ! matrix of the iq-th of them in LS block j, average over the configuration removed
      type(deck), intent(in) :: d
      integer, intent(in) :: iq,j
      real(dp), allocatable :: z(:,:)
      real(dp) :: tr,wt
      integer :: i,k,n,a,b,ip3
      n=0; do i=1,d%np; if(lx(i)) n=n+1; if(n==iq) exit; end do
      ip3=i; allocate(z(d%n(j),d%n(j))); k=0; tr=0; wt=0
      do i=1,d%nb
         if(d%c(i)/=2) cycle
         do a=1,d%n(i); do b=1,a
            k=k+1; if(i==j) then; z(a,b)=d%par(ip3)%v(k); z(b,a)=z(a,b); end if
         end do
         tr=tr+(2*d%l(i)+1)*(2*d%s(i)+1)*d%par(ip3)%v(k); wt=wt+(2*d%l(i)+1)*(2*d%s(i)+1); end do
      end do
      do a=1,d%n(j); z(a,a)=z(a,a)-tr/wt; end do
    end function
    function nlname(k) result(q)
      integer, intent(in) :: k
      character(4) :: q
      write(q,'(i2,a1)') cf(g)%n(k),achar(iachar(lsym(cf(g)%l(k)+1:cf(g)%l(k)+1))+32); q=adjustl(q)
    end function
    real(dp) function exrms()
      ! rms effect of excitation nv, without what RCG has as parameters
      real(dp) :: q(na,2),x(na,2),wj,jj,s
      real(dp), allocatable :: z(:,:)
      integer :: nj,i,k,n,ip2
      q=0; x=0; s=0
      do ip2=1,2                               ! 1: projections, 2: remainder
         do nj=1,nscr
            if(nst(ic,nj)==0) cycle
            wj=weight(sjs(nj)); jj=(wj-1)/2; allocate(z(nst(ic,nj),nst(ic,nj))); z=0; n=0
            do i=1,mb
               if(jj<abs(bl(i)-bs2(i)).or.jj>bl(i)+bs2(i)) cycle
               z(n+1:n+bn(i),n+1:n+bn(i))=wex(i,nv)%a; n=n+bn(i)
            end do
            if(ip2==1) then
               do i=1,n; q(1,1)=q(1,1)+wj*z(i,i); end do
               do k=2,na; q(k,1)=q(k,1)+wj*sum(z*own(ip+k-1,nj)%a); end do
            else
               do i=1,n; z(i,i)=z(i,i)-x(1,1); end do
               do k=2,na; z=z-x(k,1)*own(ip+k-1,nj)%a; end do
               s=s+wj*sum(z*z)
               if(split) write(25) iset,ic,nint(2*jj),n,line(1:36),z
            end if
            deallocate(z)
         end do
         if(ip2==1) call lsq(na,gm,q,x)
      end do
      exrms=1000*sqrt(s/ntr)
    end function
    subroutine compare(v,jp)
      ! F and G matrices of a deck against those of the run to be extended
      real(dp), intent(in) :: v(:)
      integer, intent(in) :: jp
      integer :: nj,i,k,i1,i2,n
      real(dp) :: jj
      do nj=1,nscr
         if(nst(ic,nj)==0) cycle
         jj=(weight(sjs(nj))-1)/2; k=0; n=0
         do i=1,mb
            if(jj<abs(bl(i)-bs2(i)).or.jj>bl(i)+bs2(i)) then; k=k+bn(i)*(bn(i)+1)/2; cycle; end if
            do i1=1,bn(i); do i2=1,i1; k=k+1
               if(n+i1>nst(ic,nj)) call fail('number of states differs for '//name(c0+ic))
               if(abs(own(ip+jp,nj)%a(n+i1,n+i2)-v(k))>1d-6) call fail('basis states differ for '//name(c0+ic))
            end do; end do
            n=n+bn(i)
         end do
      end do
    end subroutine
    real(dp) function weight(q)
      character(8), intent(in) :: q
      real(dp) :: jj
      read(q(index(q,'=')+1:),*) jj; weight=2*jj+1
    end function
    real(dp) function tr(i,j,nj)
      integer, intent(in) :: i,j,nj
      integer :: k
      if(i==1.and.j==1) then; tr=nst(ic,nj)
      else if(i==1) then; tr=0; do k=1,nst(ic,nj); tr=tr+own(ip+j-1,nj)%a(k,k); end do
      else; tr=sum(own(ip+i-1,nj)%a*own(ip+j-1,nj)%a)
      end if
    end function
    real(dp) function trw(i,k,nj)
      integer, intent(in) :: i,k,nj
      integer :: g
      if(i==1) then; trw=0; do g=1,nst(ic,nj); trw=trw+w(2*ic-2+k,nj)%a(g,g); end do
      else; trw=sum(own(ip+i-1,nj)%a*w(2*ic-2+k,nj)%a)
      end if
    end function
    subroutine putpar(a,b,w3,wx)
      character(10), intent(in) :: a(:),w3,wx
      character(10), intent(out) :: b(:)
      integer :: i,j,k
      i=0; j=0
      do k=1,j1x
         b(j+1:j+npj(k,k))=a(i+1:i+npj(k,k)); i=i+npj(k,k); j=j+npj(k,k)+2; b(j-1)=w3; b(j)=wx
      end do
      b(j+1:)=a(i+1:)
    end subroutine
    subroutine skipset
      integer :: a1,a2,a3,a4,i,j
      read(12) a1,a2,a3,a4
      do i=1,a2; do j=1,2+a3-a4+1; read(12); end do; end do
    end subroutine
    subroutine findset(n)
      ! position OUTGINE at the first line of set n, past the tables for a plot of
      ! the spectrum that RCG may put first
      integer, intent(in) :: n
      character(80) :: t
      integer :: k,q(7),e
      rewind(11); k=0
      do
         read(11,'(a)',iostat=e) t; if(e/=0) call fail('configuration set missing in OUTGINE')
         read(t(1:35),'(7i5)',iostat=e) q
         if(e==0.and.t(5:5)/=' '.and.t(6:35)/=' ') k=k+1
         if(e==0.and.t(5:5)/=' '.and.t(6:35)/=' ') read(11,'(a)') t   ! second line of the header
         if(k==n) exit
      end do
      backspace(11); backspace(11)
    end subroutine
  end subroutine
  subroutine prior
    ! expected values of the parameters for RCE.  The ratios to Hartree-Fock are
    ! medians over the fits of Cr II, Mn II and Fe II by R. L. Kurucz, and the
    ! standard deviations their scatter, not less than 0.03.  They are good for
    ! 3d ions.  In a name, l and l' are the shells and = marks two electrons of
    ! one subshell; MIX are the configuration-interaction parameters.  EAV gets the
    ! standard deviation 4000 cm-1; ALPHA, BETA and T are values in 1000 cm-1.
    ! T1, T2, W3 and WX and parameters equal to zero stay as they are
    integer, parameter :: nt=24
    character(8) :: tn(nt+100)
    real(dp) :: tr(nt+100),ts(nt+100),unit,h,x,sg,shr(2)
    integer :: nset,nc(2),ls(ks,mc),occ(ks,mc),i,j,k,ios,kset,ic,lf,np,n,nl
    character(18) :: name(mc)
    character(400) :: q
    character(8) :: cl
    character(1) :: a
    character(8), parameter :: abs3(3)=[character(8) :: 'ALPHA','BETA','T']   ! given in 1000 cm-1
    character(80), allocatable :: card(:)
    logical :: par
    tn(:nt)=[character(8) :: 'EAV','ALPHA','BETA','ZETA(d)','ZETA(p)','F2(dd=)','F4(dd=)','F2(pp=)', &
         'F2(dd)','F4(dd)','G0(dd)','G2(dd)','G4(dd)','F2(dp)','G1(dp)','G3(dp)','G2(ds)','G0(ss)', &
         'G1(sp)','G2(sd)','ZETA','OTHER','MIX','T']
    tr(:nt)=[1d0,.045d0,.45d0,1d0,1.35d0,.81d0,.81d0,.78d0,.97d0,1.02d0,1.02d0,1.05d0,1.05d0,.90d0,.89d0, &
         .75d0,.80d0,.92d0,.69d0,.80d0,1d0,.85d0,.80d0,-.004d0]
    ts(:nt)=[4d0,.02d0,.40d0,.03d0,.07d0,.03d0,.03d0,.03d0,.05d0,.05d0,.05d0,.05d0,.05d0,.08d0,.04d0, &
         .20d0,.05d0,.03d0,.03d0,.05d0,.10d0,.12d0,.10d0,.003d0]
    n=nt; shr=[.15d0,.06d0]
    open(14,file='RCFIN',status='old',iostat=ios)
    if(ios==0) then
       do
          read(14,'(a)',iostat=ios) q; if(ios/=0) exit
          q=adjustl(q); if(q(1:6)/='PRIOR ') cycle
          n=n+1; if(n>nt+100) call fail('too many PRIOR lines in RCFIN')
          read(q(7:),*,iostat=ios) tr(n),ts(n),tn(n); if(ios/=0) call fail('PRIOR line of RCFIN: '//trim(q))
       end do
       close(14)
    end if
    call readcards(nset,nc,ls,occ,name)
    open(10,file='ING11',status='old'); read(10,'(a)') q; close(10)
    read(q(51:60),*,iostat=ios) unit; if(ios/=0.or.unit<=0d0) unit=1000d0
    open(11,file='RCEINP',status='old',iostat=ios); if(ios/=0) call fail('no RCEINP')
    open(12,file='RCEINP.P'); par=.false.; kset=0; allocate(card(20000)); np=0; nl=0; ic=0
    do
       read(11,'(a)',iostat=ios) q
       if(par.and.(ios/=0.or.q(:10)==' '.or.index('0123456789',q(5:5))>0.and.q(1:4)==' ')) then
          write(12,'(a)') ' PRIOR                      4.000'
          do i=1,np; write(12,'(a)') trim(card(i)); end do
          write(12,'(a,f14.6)') ' SHARED A       ',shr(1); write(12,'(a,f14.6)') ' SHARED B       ',shr(2); write(12,'(a)') ' '
          par=.false.
       end if
       if(ios/=0) exit
       if(index(q,'PARAMETER FLAG')>0) then
          par=.true.; kset=kset+1; np=0; nl=0; if(kset>nset) call fail('RCEINP and ING11 do not agree')
          ic=0; if(kset==2) ic=nc(1)
          write(12,'(a)') trim(q); cycle
       end if
       if(index(q,'PRIOR')==2) call fail('RCEINP already has a PRIOR block')
       if(.not.par) then; write(12,'(a)') trim(q); cycle; end if
       nl=nl+1; read(q(11:43),'(i5,2f14.4)',iostat=ios) lf,h,x; if(ios/=0) call fail('parameter card of RCEINP: '//trim(q))
       if(q(1:3)=='EAV') ic=ic+1
       a=' '; cl=q(:8)
       if(q(1:3)=='EAV') then; cl='EAV'
       else if(q(44:80)/=' ') then; cl='MIX'; a='A'
       else if(q(1:2)=='T(') then; cl='T'
       else if(q(1:5)=='ZETA ') then; read(q(6:6),'(i1)') i; cl='ZETA('//low(ls(i,ic))//')'
       else if(index('FG',q(1:1))>0.and.q(3:3)=='(') then
          read(q(4:5),'(2i1)') i,j; cl=q(1:3)//low(ls(i,ic))//low(ls(j,ic))//')'
          if(i==j) then; cl(6:7)='=)'; if(occ(i,ic)>2) a='B'; end if
       end if
       if(cl(1:2)=='W3'.or.cl(1:2)=='WX'.or.cl(1:2)=='T1'.or.cl(1:2)=='T2'.or.(h==0d0.and..not.any(cl==abs3).and.cl/='EAV')) then
          write(12,'(a10,i5,a)') q(:10),-100,trim(q(16:)); cycle    ! stays as it is
       end if
       k=0
       do i=1,n; if(tn(i)==cl) k=i; end do
       if(k==0) then
          do i=1,n
             if(cl(1:4)=='ZETA'.and.tn(i)=='ZETA'.or.cl(1:4)/='ZETA'.and.tn(i)=='OTHER') k=i
          end do
       end if
       x=h*tr(k); sg=max(abs(x)*ts(k),5d0/unit)
       if(cl=='EAV') then; x=h; sg=ts(k)*1000d0/unit; end if
       if(any(cl==abs3)) then; x=tr(k)*1000d0/unit; sg=ts(k)*1000d0/unit; end if
       write(12,'(a10,i5,f14.6,a)') q(:10),-99,x,trim(q(30:))
       np=np+1; if(np>size(card)) call fail('too many parameters')
       write(card(np),'(i5,1x,a10,2f14.6,1x,a1)') nl,q(:10),x,sg,a
    end do
    if(kset==0) call fail('no parameters in RCEINP')
    write(*,'(a)') ' RCF: RCEINP.P WRITTEN'
  contains
    character(1) function low(l)
      integer, intent(in) :: l
      low=achar(iachar(lsym(l+1:l+1))+32)
    end function
  end subroutine
  subroutine tune
    ! Corrections of the energy matrices after a fit.  Inside every block of LS
    ! states of one configuration with the same L and S, a symmetric matrix, the
    ! same for all J, is added to the energy matrix.  Its elements are taken to be
    ! random with standard deviation sg, and the levels to be measured with the
    ! error se; the most probable matrices then follow from the deviations of
    ! the known levels.  Two levels i, j are correlated by
    !     K(i,j) = sg**2 SUM_blocks (v_i . v_j)**2,
    ! v being the parts of their eigenvectors in the block.  Configurations and
    ! terms without known levels stay as they are.
    type jblock
       integer :: n=0
       real(dp) :: j
       integer, allocatable :: c(:),b(:),p(:)          ! configuration, LS block, place in it
       character(8), allocatable :: id(:)
       real(dp), allocatable :: h(:,:),w(:,:),v0(:,:),v(:,:),e0(:),e(:)
    end type
    type(jblock), allocatable :: q(:)
    type(sq), allocatable :: d(:)
    integer, parameter :: mb=4000
    integer :: nset,nc(2),ls(ks,mc),occ(ks,mc),iset,ncd,nscr,npar,j1x,i,j,k,l,m,n,ic,ios,i1,i2,nl,nk,nbl,it,c0,nold,far
    integer, allocatable :: npj(:,:),ncfg(:),lj(:),lr(:),cur(:),bc(:),bn(:),ow(:),kf(:)
    character(8), allocatable :: bid(:,:)
    character(4), allocatable :: bt(:)
    character(10), allocatable :: yid(:,:)
    character(18) :: name(mc)
    character(200) :: t
    character(8) :: sj
    character(4) :: tm
    character(10), allocatable :: pn(:)
    character(2) :: cq
    logical :: ex
    logical, allocatable :: use(:)
    real(dp) :: unit,sg,se,cl,tl,x,y,s1,s2
    real(dp), allocatable :: pv(:),a(:,:),eo(:),ec(:),cj(:),g(:,:),rh(:),qi(:),e1(:),big(:)
    sg=100; se=20; cl=600; tl=3
    open(14,file='RCFIN',status='old',iostat=ios)
    if(ios==0) then
       do
          read(14,'(a)',iostat=ios) t; if(ios/=0) exit
          t=adjustl(t); if(t(1:5)/='TUNE ') cycle
          t=trim(t(6:))//' /'; read(t,*,iostat=ios) sg,se,cl,tl; if(ios/=0.or.sg<=0d0.or.se<=0d0.or.tl<0d0) call fail('TUNE line of RCFIN: '//trim(t))
       end do
       close(14)
    end if
    call readcards(nset,nc,ls,occ,name)
    open(10,file='ING11',status='old'); read(10,'(a)') t; close(10)
    read(t(51:60),*,iostat=ios) unit; if(ios/=0.or.unit<=0d0) unit=1000d0
    sg=sg/unit; se=se/unit; cl=cl/unit
    inquire(file='TAPE2E.W',exist=ex)
    if(ex) then; open(12,file='TAPE2E.W',status='old',form='unformatted')
    else; open(12,file='TAPE2E',status='old',form='unformatted',iostat=ios); if(ios/=0) call fail('no TAPE2E.W and no TAPE2E'); end if
    open(11,file='RCEOUT',status='old',iostat=ios); if(ios/=0) call fail('no RCEOUT')
    open(23,file='TAPEW',status='replace',form='unformatted'); open(24,file='INGW',status='replace')
    open(9,file='TUNEOUT',status='replace'); write(24,'(a)') '  SET CONF  W3        WX'
    write(9,'(a,3f8.1)') ' RCF TUNE: CORRECTIONS, LEVEL ERROR, LARGEST DEVIATION (CM-1)',sg*unit,se*unit,cl*unit
    c0=0
    do iset=1,nset
       read(12) ncd,nscr,npar,j1x; backspace(12)
       if(j1x/=nc(iset)) call fail('ING11 and the matrices do not agree')
       allocate(npj(j1x,j1x),pn(npar),pv(npar),ow(npar),q(nscr)); npj=0
       read(12) ncd,nscr,npar,j1x,((npj(i,j),j=i,j1x),i=1,j1x)
       ow=0; k=0
       do ic=1,j1x; ow(k+1)=ic; k=k+npj(ic,ic); end do    ! the average energies
       ! ------------------------------------------------ levels and parameters
       do i=1,3                                 ! control card, names, card of RCE
          if(i==2) then
             do k=1,1+j1x/7; read(11,'(a)',iostat=ios) t; end do
          else
             do; read(11,'(a)',iostat=ios) t; if(ios/=0) call fail('RCEOUT holds too few sets'); if(t/=' ') exit; end do
          end if
       end do
       allocate(eo(30000),ec(30000),cj(30000),kf(30000)); nl=0
       do
          read(11,'(a)',iostat=ios) t; if(ios/=0) call fail('no parameters in RCEOUT')
          if(index(t,'PARAMETER FLAG')>0) exit
          if(t==' ') cycle
          nl=nl+1; if(nl>30000) call fail('too many levels')
          i=index(t,'.'); j=i+verify(t(i+1:),'0123456789')     ! the flag follows the first number
          read(t(:j-1),*,iostat=ios) eo(nl); if(ios==0) read(t(j+1:24),*,iostat=ios) ec(nl)
          if(ios==0) read(t(25:28),*,iostat=ios) k; cq=t(29:30)
          if(ios/=0) call fail('level line of RCEOUT: '//trim(t))
          kf(nl)=0; if(t(j:j)=='*') kf(nl)=1; cj(nl)=k; if(cq=='/2') cj(nl)=k/2d0
       end do
       do i=1,npar
          read(11,'(a)',iostat=ios) t; if(ios==0) read(t(:29),'(a10,5x,f14.6)',iostat=ios) pn(i),pv(i)
          if(ios/=0) call fail('parameters of RCEOUT and of the matrices do not agree')
          if((pn(i)(1:4)=='EAV ').neqv.(ow(i)>0)) call fail('RCEOUT does not belong to these matrices: '//pn(i))
       end do
       do                                        ! to the next set
          read(11,'(a)',iostat=ios) t; if(ios/=0) exit
          if(t(5:5)/=' '.and.t(1:4)==' '.and.verify(trim(t(:35)),' 0123456789.-+')==0) then; backspace(11); exit; end if
       end do
       ! ------------------------------------------------ energy matrices
       allocate(bc(mb),bn(mb),bt(mb)); nbl=0; bn=0
       do l=1,nscr
          read(12) i1,i2,sj,m; backspace(12); allocate(ncfg(m),yid(m,2),a(m,m)); read(12) i1,i2,sj,m,ncfg,yid; read(12)
          associate(z=>q(l))
            z%n=m; allocate(z%c(m),z%b(m),z%p(m),z%id(m),z%h(m,m),z%w(m,m),z%v0(m,m),z%v(m,m),z%e0(m),z%e(m))
            z%c=ncfg; z%h=0; z%w=0; z%j=(weight(sj)-1)/2
            do i=1,npar
               if(ow(i)>0) then
                  do k=1,m; if(ncfg(k)==ow(i)) z%h(k,k)=z%h(k,k)+pv(i); end do; cycle
               end if
               call unpk(12,m,a)
               do k=1,m; do j=1,k-1; x=a(k,j)+a(j,k); a(k,j)=x; a(j,k)=x; end do; end do
               z%h=z%h+pv(i)*a; if(pn(i)(1:3)=='W3 '.or.pn(i)(1:3)=='WX ') z%w=z%w+pv(i)*a
            end do
            read(12)
            do i=1,m                             ! the LS block of a state
               z%id(i)=yid(i,1)(:8); j=max(index(yid(i,1),')',.true.),index(yid(i,1),']',.true.),index(yid(i,1),'>',.true.))
               tm=adjustl(yid(i,1)(j+1:)); k=verify(tm,'0123456789'); if(j==0.or.k<2) call fail('no LS term in the label '//yid(i,1))
               tm=tm(:k); k=0
               do n=1,nbl; if(bc(n)==ncfg(i).and.bt(n)==tm) k=n; end do
               if(k==0) then; nbl=nbl+1; if(nbl>mb) call fail('too many LS blocks'); k=nbl; bc(k)=ncfg(i); bt(k)=tm; end if
               z%b(i)=k; z%p(i)=count(z%b(:i-1)==k)+1
            end do
          end associate
          deallocate(ncfg,yid,a)
       end do
       do l=1,nscr; do i=1,q(l)%n; bn(q(l)%b(i))=max(bn(q(l)%b(i)),q(l)%p(i)); end do; end do
       allocate(bid(max(1,maxval(bn)),nbl)); bid=' '
       do l=1,nscr; do i=1,q(l)%n; associate(z=>q(l))
          if(bid(z%p(i),z%b(i))==' ') bid(z%p(i),z%b(i))=z%id(i)
          if(bid(z%p(i),z%b(i))/=z%id(i).or.count(z%b==z%b(i))/=bn(z%b(i))) call fail('LS blocks differ between J values')
       end associate; end do; end do
       allocate(d(nbl)); do i=1,nbl; allocate(d(i)%a(bn(i),bn(i))); d(i)%a=0; end do
       !$omp parallel do schedule(dynamic,1)
       do l=1,nscr; q(l)%v0=q(l)%h; call eigsym(q(l)%n,q(l)%v0,q(l)%e0); q(l)%v=q(l)%v0; q(l)%e=q(l)%e0; end do
       ! ------------------------------------------------ the known levels
       allocate(lj(nl),lr(nl),cur(nl),use(nl)); lj=0; use=.false.; nold=0; far=0
       do l=1,nscr
          if(count(abs(cj(:nl)-q(l)%j)<.1d0)/=q(l)%n) call fail('numbers of levels in RCEOUT and of states differ')
          do i=1,nl
             if(abs(cj(i)-q(l)%j)>.1d0) cycle
             lj(i)=l; lr(i)=minloc(abs(q(l)%e0-ec(i)),1); if(abs(q(l)%e0(lr(i))-ec(i))>20/unit+1d-6*abs(ec(i))) nold=nold+1
             if(kf(i)==1) cycle
             if(abs(eo(i)-q(l)%e0(lr(i)))>cl) then; far=far+1; else; use(i)=.true.; end if
          end do
       end do
       if(nold>0) call fail('energies in RCEOUT are not those of the matrices; same run, fitted parameters?')
       nk=0; do i=1,nl; if(.not.use(i)) cycle; nk=nk+1; kf(nk)=i; end do; cur=lr
       allocate(g(nk,nk),rh(nk),qi(nk),e1(nk)); e1=se**2      ! variances of the levels
       do it=1,8
          if(nk==0) exit
          do i=1,nk
             l=lj(kf(i)); k=cur(kf(i)); rh(i)=eo(kf(i))-q(l)%e(k)
             associate(z=>q(l)); do m=1,z%n; do n=1,z%n; if(z%b(n)==z%b(m)) rh(i)=rh(i)+z%v(n,k)*z%v(m,k)*d(z%b(m))%a(z%p(n),z%p(m)); end do; end do; end associate
          end do
          !$omp parallel do schedule(dynamic,4) private(i,k,m,n,x,big,i1)
          do i=1,nk
             do k=i,nk
                allocate(big(nbl)); big=0
                associate(z=>q(lj(kf(i))),y1=>q(lj(kf(k))))
                  ! v_i . v_k in every block; both J must hold it
                  call dots(z%n,z%b,z%p,z%v(:,cur(kf(i))),y1%n,y1%b,y1%p,y1%v(:,cur(kf(k))),big)
                end associate
                g(i,k)=sg**2*sum(big**2); deallocate(big)
             end do
          end do
          do i=1,nk; g(i:,i)=g(i,i:); g(i,i)=g(i,i)+e1(i); end do
          call cholsol(nk,g,rh,qi)
          ! a level that does not follow the others loses weight
          if(tl>0d0) then; do i=1,nk; e1(i)=(e1(i)+se**2*(1+(e1(i)*rh(i)/(tl*se))**2))/2; end do; end if
          do i=1,nbl; d(i)%a=0; end do
          do i=1,nk
             associate(z=>q(lj(kf(i)))); k=cur(kf(i))
               do m=1,z%n; do n=1,z%n
                  if(z%b(n)==z%b(m)) d(z%b(m))%a(z%p(n),z%p(m))=d(z%b(m))%a(z%p(n),z%p(m))+sg**2*rh(i)*z%v(n,k)*z%v(m,k)
               end do; end do
             end associate
          end do
          !$omp parallel do schedule(dynamic,1) private(m,n)
          do l=1,nscr
             associate(z=>q(l))
               z%v=z%h
               do m=1,z%n; do n=1,z%n; if(z%b(n)==z%b(m)) z%v(n,m)=z%v(n,m)+d(z%b(m))%a(z%p(n),z%p(m)); end do; end do
               call eigsym(z%n,z%v,z%e)
             end associate
          end do
          do i=1,nl; cur(i)=maxloc(abs(matmul(q(lj(i))%v0(:,lr(i)),q(lj(i))%v)),1); end do
       end do
       ! ------------------------------------------------ report and files
       s1=0; s2=0
       do i=1,nk; k=kf(i); s1=s1+(eo(k)-q(lj(k))%e0(lr(k)))**2; s2=s2+(eo(k)-q(lj(k))%e(cur(k)))**2; end do
       if(nk>0) then; s1=sqrt(s1/nk)*unit; s2=sqrt(s2/nk)*unit; end if
       write(*,'(a,i2,a,i5,a,i4,a,f8.1,a,f8.1,a)') ' RCF: SET',iset,':',nk,' LEVELS USED,',far,' TOO FAR; RMS DEVIATION',s1,' ->',s2,' CM-1'
       write(9,'(/a,i2,a,i5,a,i4,a,f8.1,a,f8.1)') ' SET',iset,':',nk,' LEVELS USED,',far,' TOO FAR; RMS DEVIATION',s1,' ->',s2
       ! a level predicted from all others: measured value - rh/qi
       if(nk>4) then
          do i=1,nk; e1(i)=abs(rh(i)/qi(i))*unit; end do
          write(*,'(a,3f8.1)') '      EVERY LEVEL PREDICTED FROM THE OTHERS: MEDIAN DEVIATION, 80 PERCENT, RMS',rank1(.5d0),rank1(.8d0),sqrt(sum(e1**2)/nk)
          write(9,'(a,3f8.1)') ' EVERY LEVEL PREDICTED FROM THE OTHERS: MEDIAN DEVIATION, 80 PERCENT, RMS',rank1(.5d0),rank1(.8d0),sqrt(sum(e1**2)/nk)
          do i=1,nk; e1(i)=abs(eo(kf(i))-q(lj(kf(i)))%e0(lr(kf(i))))*unit; end do
          write(*,'(a,3f8.1)') '      THE SAME BEFORE THE CORRECTIONS                                         ',rank1(.5d0),rank1(.8d0),sqrt(sum(e1**2)/nk)
          write(9,'(a,3f8.1)') ' THE SAME BEFORE THE CORRECTIONS                                         ',rank1(.5d0),rank1(.8d0),sqrt(sum(e1**2)/nk)
       end if
       write(9,'(/a)') ' CORRECTIONS (CM-1) OF THE STATES:  CONFIGURATION, STATE, DIAGONAL ELEMENT, LARGEST OTHER ELEMENT'
       do i=1,nbl; do j=1,bn(i)
          x=0; do k=1,bn(i); if(k/=j) x=max(x,abs(d(i)%a(j,k))); end do
          if(max(x,abs(d(i)%a(j,j)))*unit>.05d0) write(9,'(1x,a,2x,a,2f10.1)') name(c0+bc(i)),bid(j,i),d(i)%a(j,j)*unit,x*unit
       end do; end do
       write(9,'(/a)') ' KNOWN LEVELS:    J    MEASURED     FITTED      TUNED   (* NOT USED)'
       do i=1,nk; use(kf(i))=.false.; k=kf(i); write(9,'(14x,f5.1,3f12.4)') cj(k),eo(k),q(lj(k))%e0(lr(k)),q(lj(k))%e(cur(k)); end do
       write(23) iset,nscr,j1x
       do ic=1,j1x; write(24,'(2i5,2f10.4,3x,a)') iset,ic,1d0,0d0,name(c0+ic); end do
       do l=1,nscr
          associate(z=>q(l))
            write(23) z%j,z%n; allocate(a(z%n,z%n))
            do ic=1,j1x
               a=0
               do m=1,z%n; do n=1,z%n
                  if(z%c(m)/=ic.or.z%c(n)/=ic) cycle
                  a(n,m)=z%w(n,m); if(z%b(n)==z%b(m)) a(n,m)=a(n,m)+d(z%b(m))%a(z%p(n),z%p(m))
               end do; end do
               call pksym(23,z%n,a); a=0; call pksym(23,z%n,a)
            end do
            deallocate(a)
          end associate
       end do
       deallocate(npj,pn,pv,ow,q,eo,ec,cj,kf,bc,bn,bt,bid,d,lj,lr,cur,use,g,rh,qi,e1)
       c0=c0+j1x
    end do
    close(12); close(11); close(23); close(24); close(9)
    write(*,'(a)') ' RCF: TAPEW, INGW AND TUNEOUT WRITTEN'
  contains
    real(dp) function rank1(f)
      ! the value of e1 that a fraction f of its elements does not exceed
      real(dp), intent(in) :: f
      integer :: i
      rank1=0
      do i=1,nk; if(count(e1(:nk)<=e1(i))>=f*nk.and.count(e1(:nk)<e1(i))<f*nk) rank1=e1(i); end do
    end function
    real(dp) function weight(s)
      ! 2J+1 from '  J= 1.5'
      character(8), intent(in) :: s
      real(dp) :: z
      read(s(index(s,'=')+1:),*) z; weight=2*z+1
    end function
    subroutine dots(n1,b1,p1,v1,n2,b2,p2,v2,s)
      integer, intent(in) :: n1,n2,b1(:),p1(:),b2(:),p2(:)
      real(dp), intent(in) :: v1(:),v2(:)
      real(dp), intent(inout) :: s(:)
      real(dp) :: f(size(bid,1),size(bid,2))
      integer :: i
      f=0; do i=1,n1; f(p1(i),b1(i))=v1(i); end do
      do i=1,n2; s(b2(i))=s(b2(i))+f(p2(i),b2(i))*v2(i); end do
    end subroutine
  end subroutine
  subroutine cholsol(n,g,x,q)
    ! solves g x = x for a positive definite matrix; q: diagonal of its inverse
    integer, intent(in) :: n
    real(dp), intent(inout) :: g(n,n),x(n)
    real(dp), intent(out) :: q(n)
    real(dp) :: y(n)
    integer :: i,j
    do j=1,n
       if(j>1) g(j:n,j)=g(j:n,j)-matmul(g(j:n,1:j-1),g(j,1:j-1))
       if(g(j,j)<=0d0) call fail('matrix of the levels is not positive')
       g(j:n,j)=g(j:n,j)/sqrt(g(j,j))
    end do
    do i=1,n; x(i)=(x(i)-dot_product(g(i,1:i-1),x(1:i-1)))/g(i,i); end do
    do i=n,1,-1; x(i)=(x(i)-dot_product(g(i+1:n,i),x(i+1:n)))/g(i,i); end do
    !$omp parallel do private(i,y) schedule(dynamic,8)
    do j=1,n
       y=0; y(j)=1/g(j,j)
       do i=j+1,n; y(i)=-dot_product(g(i,j:i-1),y(j:i-1))/g(i,i); end do
       q(j)=sum(y(j:n)**2)
    end do
  end subroutine
  subroutine eigsym(n,a,d)
    ! eigenvalues, ascending, and vectors (columns of a) of a symmetric matrix:
    ! Householder reduction and implicit QL
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n,n)
    real(dp), intent(out) :: d(n)
    real(dp) :: e(n),u(n),p(n),h,f,g,s,c,b,r,t(n)
    real(dp), allocatable :: z(:,:)
    integer :: i,j,k,l,m,it
    allocate(z(n,n)); z=0; do i=1,n; z(i,i)=1; end do
    do k=1,n-2
       s=sqrt(sum(a(k+1:n,k)**2)); if(s==0d0) cycle
       u(k+1:n)=a(k+1:n,k); u(k+1)=u(k+1)+sign(s,u(k+1)); h=sum(u(k+1:n)**2)/2; if(h==0d0) cycle
       p(k+1:n)=0; do j=k+1,n; p(k+1:n)=p(k+1:n)+a(k+1:n,j)*u(j); end do
       p(k+1:n)=p(k+1:n)/h; f=dot_product(u(k+1:n),p(k+1:n))/(2*h); p(k+1:n)=p(k+1:n)-f*u(k+1:n)
       do j=k+1,n; a(k+1:n,j)=a(k+1:n,j)-u(k+1:n)*p(j)-p(k+1:n)*u(j); end do
       a(k+1,k)=-sign(s,u(k+1)); a(k,k+1)=a(k+1,k)
       t=0; do j=k+1,n; t=t+z(:,j)*u(j); end do
       do j=k+1,n; z(:,j)=z(:,j)-t*(u(j)/h); end do
    end do
    do i=1,n; d(i)=a(i,i); end do
    e=0; do i=1,n-1; e(i)=a(i+1,i); end do
    do l=1,n
       it=0
       do
          do m=l,n-1; if(abs(e(m))<=epsilon(1d0)*(abs(d(m))+abs(d(m+1)))) exit; end do
          if(m==l) exit
          it=it+1; if(it>60) call fail('eigenvalues do not converge')
          g=(d(l+1)-d(l))/(2*e(l)); r=sqrt(g*g+1); g=d(m)-d(l)+e(l)/(g+sign(r,g)); s=1; c=1; b=0
          do i=m-1,l,-1
             f=s*e(i); h=c*e(i); r=sqrt(f*f+g*g); e(i+1)=r
             if(r==0d0) then; d(i+1)=d(i+1)-b; e(m)=0; exit; end if
             s=f/r; c=g/r; g=d(i+1)-b; r=(d(i)-g)*s+2*c*h; b=s*r; d(i+1)=g+b; g=c*r-h
             t=z(:,i+1); z(:,i+1)=s*z(:,i)+c*t; z(:,i)=c*z(:,i)-s*t
          end do
          if(r==0d0.and.i>=l) cycle
          d(l)=d(l)-b; e(l)=g; e(m)=0
       end do
    end do
    do i=1,n-1
       k=i-1+minloc(d(i:n),1)
       if(k/=i) then; f=d(i); d(i)=d(k); d(k)=f; t=z(:,i); z(:,i)=z(:,k); z(:,k)=t; end if
    end do
    a=z
  end subroutine
  integer function sum1(npj,ic)
    integer, intent(in) :: npj(:,:),ic
    integer :: i
    sum1=0; do i=1,ic-1; sum1=sum1+npj(i,i); end do
  end function
  function squeeze(p,occ) result(q)
    ! parameter name with subshell numbers counted among the occupied ones
    character(10), intent(in) :: p
    integer, intent(in) :: occ(ks)
    character(10) :: q
    integer :: i,k
    q=p
    do i=4,6
       if(q(i:i)<'1'.or.q(i:i)>'8') cycle
       if(q(1:4)=='ZETA'.and.i/=6) cycle
       read(q(i:i),'(i1)') k; write(q(i:i),'(i1)') count(occ(1:k)>0)
    end do
  end function
  subroutine lsq(n,g,r,x)
    ! least squares from normal equations; dependent rows get zero
    integer, intent(in) :: n
    real(dp), intent(in) :: g(n,n),r(n,2)
    real(dp), intent(out) :: x(n,2)
    real(dp) :: a(n,n+2),d(n)
    integer :: i,j
    logical :: ok(n)
    do i=1,n; d(i)=1/sqrt(max(g(i,i),1d-300)); if(g(i,i)<1d-20) d(i)=0; end do
    do i=1,n; do j=1,n; a(i,j)=g(i,j)*d(i)*d(j); end do; a(i,n+1:)=r(i,:)*d(i); end do
    do i=1,n
       ok(i)=a(i,i)>1d-9; if(.not.ok(i)) cycle
       a(i,:)=a(i,:)/a(i,i)
       do j=1,n; if(j/=i) a(j,:)=a(j,:)-a(j,i)*a(i,:); end do
    end do
    x=0; do i=1,n; if(ok(i)) x(i,:)=a(i,n+1:)*d(i); end do
  end subroutine
  subroutine copy(i,o)
    integer, intent(in) :: i,o
    integer :: m
    character(12), allocatable :: b(:)
    read(i) m; backspace(i); allocate(b(m)); read(i) m,b; write(o) m,b
  end subroutine
end module
program rcf
  use rcfm
  character(20) :: mode
  character(300) :: prog
  integer :: nd
  call get_command_argument(1,mode); call get_command_argument(2,prog)
  select case(mode)
  case('decks'); call decks(nd)
  case('run'); call runrcg(trim(prog))
  case('fold'); call fold
  case('prior'); call prior
  case('tune'); call tune
  case('all'); call decks(nd); call runrcg(trim(prog)); call fold
  case default; write(*,'(a)') ' USAGE: rcf decks | rcf run rcgprogram | rcf fold | rcf all rcgprogram | rcf prior | rcf tune'
  end select
end program
