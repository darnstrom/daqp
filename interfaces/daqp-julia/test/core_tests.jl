using LinearAlgebra
using Random
using DAQPBase
using DAQP_jll
include(joinpath(dirname(@__FILE__), "utils.jl"))
global templib

solve_allocations(d) = @allocated DAQPBase.solve!(d)

# Use local libdaqp if available
_libdaqp = joinpath(pkgdir(DAQPBase),"libdaqp."*Libc.Libdl.dlext)
if isfile(_libdaqp)
    local_lib = true
    @info "Using local libdaqp"
    DAQP_jll.libdaqp = _libdaqp
else
    local_lib = false
end

# API Tests
Random.seed!(1234)
nQPs,nLPs = 100,100;
n = 100; m = 500; ms = 50;
nAct = 80
kappa = 1e2
tol = 1e-4
@testset "Quadprog (C)" begin
    for nQP in 1:nQPs
        xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa);
        x,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense);
        @test norm(xref-x) < tol;
    end
    # Test quadprog interface by passing settings
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa);
    s = settings(DAQPBase.Model(),Dict(:iter_limit=>1))
    x,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense;settings=s)
    @test exitflag == -4
end

@testset "Zero-row equality" begin
    exitflag, _ = setup(
        DAQPBase.Model(), ones(1, 1), zeros(1), zeros(1, 1), [1.0], [1.0],
        Cint[DAQPBase.EQUALITY])
    @test exitflag == DAQPBase.INFEASIBLE
end

@testset "Quadprog (one-sided)" begin
    for nQP in 1:10
        _,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa);
        blower = fill(-1e30,length(bupper))
        xref,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense);
        x,fval,exitflag,info = quadprog(H,f,A,bupper);
        @test norm(xref-x) < tol;
    end
end
@testset "Quadprog (C)" begin
    for nQP in 1:10
        xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa);
        x,fval,exitflag,info = DAQPBase.quadprog(DAQPBase.QPj(H,f,A,bupper,blower,sense));
        @test norm(xref-x) < tol;
    end
end

@testset "Linprog (C)" begin
    for nQP in 1:nQPs
        xref,f,A,bupper,blower,sense = generate_test_LP(n,m,ms);
        x,fval,exitflag,info = linprog(f,A,bupper,blower,sense);
        @test abs(f'*(xref-x)) < tol;
    end

    # A boundary gradient step must carry its blocking constraint into the
    # next inner solve. Without the direct activation this LP cycles until
    # the iteration limit.
    f_cycle = [
         0.39565845534355815;  1.0547224186098394;
        -0.6079736130218228;   0.08664354239083986
    ]
    A_cycle = [
         0.02567471103491733   1.7939107275243051  -1.5930403662318176  -1.6268049010944303;
         0.17430767539690895   0.9393983598218338   1.3853828760377995  -0.12156671583176686;
         0.1501841861988604    1.3229055909658318   0.06340819575037879  0.00444070515780678;
        -0.3381833190415828   -0.8034139813242723   1.1295816385119204  -0.13300267414467912;
         0.8222305102124798   -0.4876066796950338   1.6040189329364452   1.4786982612616595
    ]
    bu_cycle = [
         0.6219967993947606; -1.7148261687971498; -4.035856723121925;
         0.42802173327763904; -2.1046708743722897; 2.1244179526639546;
         3.3321342110568404
    ]
    bl_cycle = [
        -0.5562536036016433; -2.5667350684115884; -5.200480703737678;
        -0.5024572486929929; -2.1713208424238117; 1.4858484259752665;
         1.8907523366788457
    ]
    x_cycle_ref = [
         0.30757892308706225; -1.7148261687971498;
         0.7856067762605017;   0.27583126130300034
    ]
    x_cycle,_,ef_cycle,info_cycle = linprog(
        f_cycle, A_cycle, bu_cycle, bl_cycle, zeros(Cint, 7))
    @test ef_cycle == DAQPBase.OPTIMAL
    @test norm(x_cycle-x_cycle_ref, Inf) < tol
    @test info_cycle.iterations <= 20
end

@testset "Linprog (one-sided)" begin
    for nQP in 1:10
        _,f,A,bupper,blower,sense = generate_test_LP(n,m,ms);
        blower = fill(-1e30,length(bupper))
        xref,fval,exitflag,info = linprog(f,A,bupper,blower,sense);
        x,fval,exitflag,info = linprog(f,A,bupper);
        @test abs(f'*(xref-x)) < tol;
    end
end

@testset "Unbounded QP with singular Hessian" begin
    # min 0.5 x1^2 - x2  s.t.  x1 + x2 >= 1, unbounded along x2 (issue #222)
    H = [1.0 0.0; 0.0 0.0]
    f = [0.0; -1.0]
    A = [1.0 1.0]
    bupper = [1e30; 1e30; 1e30]
    blower = [-1e30; -1e30; 1.0]
    sense = zeros(Cint,3)
    _,_,exitflag,_ = quadprog(H,f,A,bupper,blower,sense)
    @test exitflag == DAQPBase.UNBOUNDED
    _,_,exitflag,_ = linprog(f,A,bupper,blower,sense)
    @test exitflag == DAQPBase.UNBOUNDED

    # Bundle master problem (issue #222): x1 >= 0 and x5 >= 0 are implied by
    # the equalities (x1 = x5 = 1), but block the unbounded direction through
    # roundoff
    n = 28
    H = zeros(n,n); H[6:10,6:10] = I(5)
    f = zeros(n)
    f[[5;21:28]] = [151.27919502648433, -4.619938789665843, 0.24968822098988802,
                    1.4361270737496605, -0.5251791730307167, 0.5394847038306813,
                    -3.454965943031397, -3.8158174674229137, -3.496349942781965]
    A = zeros(8,n)
    A[1,1:3] = [1 1 -1]
    A[2,[1,4]] = [-1 1]
    A[3,[1,5]] = [-1 1]
    A[4:8,1] = [-5.9713117389231485, 0.09977180033089894, -4.47153905349424,
                6.565797623189027, 1.423514870996998]
    for i in 1:5
        A[3+i,[5+i,10+i,15+i]] = [1 1 -1]
    end
    A[4:8,21:28] = [1.872567499533699 0.22920204929038507 1.4063026723533851 -3.133662408092967 1.2660702980107932 -2.127779966040754 0.7742710759881403 -0.33878819195539234;
                    -1.6098722046254275 -1.8439221129240346 -1.101305444588689 1.3341738537257875 0.6938841878618023 -0.740454917652404 0.4485469222371885 2.6581696253958027;
                    2.160377174613471 -1.5011729929172053 -1.4868191564357816 -0.18737943664088103 1.056193347920882 -2.4147534014903056 -1.1447990492040527 2.5144430112792855;
                    -1.1424871008774524 2.730150778780663 -2.5380957159480215 1.688711394142188 0.12060013445052191 0.03314777008331937 2.576926220378722 2.0630587340651836;
                    -0.4477084158289073 -0.5738442734668117 -0.5322187171431682 -0.20810993815524018 -2.934332901024774 1.1253763749147792 1.5706264550828064 3.033900521223415]
    blower = zeros(n+8); blower[6:10] .= -1e30; blower[29] = 1
    bupper = fill(1e30,n+8)
    sense = zeros(Cint,n+8)
    eqs = [2,3,11,12,13,15,16,17,18,19,20,29,30,31,32,33,34,35,36]
    bupper[eqs] = blower[eqs]
    sense[eqs] .= DAQPBase.EQUALITY
    _,_,exitflag,info = quadprog(H,f,A,bupper,blower,sense)
    @test exitflag == DAQPBase.UNBOUNDED
    @test info.iterations < 100
end

@testset "Quadprog (JL)" begin
    qpj = DAQPBase.QPj()
    for selection_rule in [DAQPBase.DANTZIG, DAQPBase.BLAND]
        for nQP in 1:10
            xref,H,f,A,bupper,blower,sense = generate_test_QP(20,100,0,16,1e2);
            x,lam,AS,J,iter= DAQPBase.daqp_jl(H,f,[A;-A],[bupper;-blower],[sense;sense],Int64[];selection_rule);
            @test norm(xref-x) < tol;
        end
    end
    # Test warm start
    xref,H,f,A,bupper,blower,sense = generate_test_QP(20,100,0,16,1e2);
    x,lam,AS,J,iter= DAQPBase.daqp_jl(H,f,[A;-A],[bupper;-blower],[sense;sense],Int64[1]);
    @test norm(xref-x) < tol;
    # Test infeasible problem
    x,lam,AS,J,iter= DAQPBase.daqp_jl([1.0 0; 0 1],zeros(2),[1.0 0;-1 0],[1;-2],zeros(Cint,2),Int64[]);
    @test isinf(J)
    # Test unconstrained problem
    x,lam,AS,J,iter= DAQPBase.daqp_jl((H=[1.0 0; 0 1], f=zeros(2),
                                       A=[1.0 0;0 1], b=[1;1],
                                       senses=zeros(Cint,2)),Int64[]);
    @test isempty(AS)
end

@testset "BnB" begin
    nb = 10
    ϵb= 1e-5
    nMIQPs = 5
    for nMIQP = 1:nMIQPs
        M = randn(n,n)
        H = M'*M
        A = randn(m-ms,n);
        bupper = 20*rand(m); blower = -20*rand(m) # ensure that origin is feasible
        f = 100*randn(n); f[1:nb].=-abs.(f[1:nb]) # make it lucrative to avoid origin
        # Make first nb variables binary
        bupper[1:nb].=1
        blower[1:nb].=0
        sense = zeros(Cint,m)
        sense[1:nb].=DAQPBase.BINARY
        x,fval,exitflag,info = DAQPBase.quadprog(H,f,A,bupper,blower,sense);
        @test exitflag == 1 # was able to solve problem
        @test all((abs.(x[1:nb].-1.0).<ϵb) .| (abs.(x[1:nb]).<ϵb)) # is binary feasible
    end

    H = [1 0.5 0; 0.5 1 0.5; 0 0.5 1]
    f = [1.0;0;0]
    A = [1.0 2 3;  1 1 0]
    bu = [1.0;1;1;1e30;1e30]
    bl = [0.0;0;0;4;1]
    sense = Cint.([DAQPBase.BINARY;DAQPBase.BINARY;DAQPBase.BINARY;0;0])
    x,_,_,info = DAQPBase.quadprog(H,f,A,bu,bl,sense)
    @test norm(x-[0;1;1]) < tol

    # A binary constraint at a zero-dual endpoint is already integer feasible
    # and should not create redundant branches.
    ndeg = 8
    Hdeg = Matrix{Float64}(I, ndeg, ndeg)
    fdeg = zeros(ndeg)
    bdeg_u = ones(ndeg)
    bdeg_l = zeros(ndeg)
    sdeg = fill(Cint(DAQPBase.BINARY), ndeg)
    xdeg, _, efdeg, ideg = DAQPBase.quadprog(
        Hdeg, fdeg, zeros(0, ndeg), bdeg_u, bdeg_l, sdeg)
    @test efdeg == DAQPBase.OPTIMAL
    @test norm(xdeg, Inf) < tol
    @test ideg.nodes == 1

    # Cover the same zero-dual case for general binary constraints.
    xgen, _, efgen, igen = DAQPBase.quadprog(
        Hdeg, fdeg, Hdeg, bdeg_u, bdeg_l, sdeg)
    @test efgen == DAQPBase.OPTIMAL
    @test norm(xgen, Inf) < tol
    @test igen.nodes == 1

    # Iterative refinement uses xldl/zldl as scratch and must invalidate the
    # cached CSP substitution. Cleanup may then reuse an unchanged prefix.
    dreuse = DAQPBase.Model()
    Hreuse = Matrix{Float64}(I, 2, 2)
    Areuse = ones(1, 2)
    bureuse = [1.0, 1.0, 1.0]
    blreuse = [0.0, 0.0, 1.0]
    sreuse = Cint[DAQPBase.BINARY, DAQPBase.BINARY, DAQPBase.EQUALITY]
    DAQPBase.setup(
        dreuse, Hreuse, zeros(2), Areuse, bureuse, blreuse, sreuse)
    DAQPBase.solve(dreuse)
    wsreuse = unsafe_load(Ptr{DAQPBase.Workspace}(dreuse.work))
    @test wsreuse.n_active > 0
    reuse_field = findfirst(==(:reuse_ind), fieldnames(DAQPBase.Workspace))
    reuse_offset = fieldoffset(DAQPBase.Workspace, reuse_field)
    reuse_ptr = Ptr{Cint}(Ptr{UInt8}(dreuse.work) + reuse_offset)
    unsafe_store!(reuse_ptr, wsreuse.n_active)
    ccall((:daqp_refine_active, DAQPBase.libdaqp), Cvoid,
          (Ptr{DAQPBase.Workspace},), dreuse.work)
    @test unsafe_load(Ptr{DAQPBase.Workspace}(dreuse.work)).reuse_ind == 0

    unsafe_store!(reuse_ptr, wsreuse.n_active)
    ccall((:daqp_node_cleanup_workspace, DAQPBase.libdaqp), Cvoid,
          (Cint, Ptr{DAQPBase.Workspace}), wsreuse.n_active, dreuse.work)
    @test unsafe_load(Ptr{DAQPBase.Workspace}(dreuse.work)).reuse_ind ==
          wsreuse.n_active

    # Reusing the workspace for a new f and b (e.g., a new parameter in MPC)
    # must not keep binaries fixed or constraints active from the previous tree
    nr, msr, mar, nbr = 8, 4, 6, 4
    Lr = randn(nr,nr)
    Hr = Lr'*Lr + 0.5I
    Ar = randn(mar,nr)
    sr = zeros(Cint,msr+mar)
    sr[1:nbr] .= DAQPBase.BINARY
    sr[msr+1:msr+2] .= DAQPBase.EQUALITY
    function rand_rhs()
        bu = [ones(msr); 1 .+ rand(mar)]
        bl = [zeros(msr); -1 .- rand(mar)]
        bu[msr+1:msr+2] = bl[msr+1:msr+2] = 0.3*randn(2)
        return bu, bl
    end
    bur, blr = rand_rhs()
    dr = DAQPBase.Model()
    DAQPBase.setup(dr,Hr,randn(nr),Ar,bur,blr,sr)
    for k = 1:20
        fr = 3*randn(nr)
        bur, blr = rand_rhs()
        DAQPBase.update(dr,nothing,fr,nothing,bur,blr)
        xr,fvalr,efr,_ = DAQPBase.solve(dr)
        xq,fvalq,efq,_ = DAQPBase.quadprog(Hr,fr,Ar,bur,blr,copy(sr))
        @test efr == efq
        if efq == 1
            @test norm(Ar[1:2,:]*xr - bur[msr+1:msr+2]) < tol
            @test abs(fvalr-fvalq) < tol*(1+abs(fvalq))
        end
        # Only the equality constraints remain active between solves
        @test unsafe_load(Ptr{DAQPBase.Workspace}(dr.work)).n_active == 2
    end

end

@testset "BnB incumbent and warm start" begin
    rng_inc = MersenneTwister(1234)
    Random.seed!(1234)
    nbi = 10
    # A huge relative suboptimality tolerance prunes the root given an incumbent
    s_prune = settings(DAQPBase.Model(), Dict(:rel_subopt => 1e6))
    # Dense, diagonal, and dense Hessian with an equality constraint
    for (diagH, with_eq) in [(false,false), (false,false), (true,false), (false,true)]
        H,f,A,bu,bl,sense = generate_test_MIQP(20,60,20,nbi)
        diagH && (H = Matrix(Diagonal(diag(H))))
        if with_eq # Origin remains feasible
            sense[end] = DAQPBase.EQUALITY
            bu[end] = bl[end] = 0.0
        end
        xopt,fopt,ef,info = quadprog(H,f,A,bu,bl,sense)
        @test ef == DAQPBase.OPTIMAL
        tolf = 1e-6*(1+abs(fopt))

        # Optimal incumbent (also seeds the root with a warm-start working set)
        x1,f1,ef1,info1 = quadprog(H,f,A,bu,bl,sense; primal_start=xopt)
        @test ef1 == DAQPBase.OPTIMAL
        @test abs(f1-fopt) < tolf
        @test norm(x1-xopt) < 1e-6

        # Stale incumbent: binaries of a perturbed problem, continuous part re-optimized
        xp,_,_,_ = quadprog(H,f+30randn(rng_inc,20),A,bu,bl,sense)
        bf, lf, sf = copy(bu), copy(bl), copy(sense)
        bf[1:nbi] .= round.(xp[1:nbi]); lf[1:nbi] .= bf[1:nbi]
        sf[1:nbi] .= DAQPBase.EQUALITY
        xinc,_,efinc,_ = quadprog(H,f,A,bf,lf,sf)
        if efinc == DAQPBase.OPTIMAL
            x2,f2,ef2,info2 = quadprog(H,f,A,bu,bl,sense; primal_start=xinc)
            @test ef2 == DAQPBase.OPTIMAL
            @test abs(f2-fopt) < tolf
            # The incumbent is returned when nothing better is found
            x5,_,ef5,info5 = quadprog(H,f,A,bu,bl,sense; primal_start=xinc, settings=s_prune)
            @test ef5 == DAQPBase.OPTIMAL
            @test info5.nodes == 1
            @test norm(x5-xinc) < 1e-6
        end

        # Candidates that are not integer feasible, or infeasible, are ignored
        for perturb! in [x->(x[1] = 0.5), x->(x[end] += 1e3)]
            xbad = copy(xopt); perturb!(xbad)
            x3,f3,ef3,info3 = quadprog(H,f,A,bu,bl,sense; primal_start=xbad)
            @test ef3 == DAQPBase.OPTIMAL
            @test abs(f3-fopt) < tolf
            @test info3.nodes == info.nodes
        end

        # Dual warm start
        x4,f4,ef4,_ = quadprog(H,f,A,bu,bl,sense; dual_start=info.λ)
        @test ef4 == DAQPBase.OPTIMAL
        @test abs(f4-fopt) < tolf

        # Repeated solves must not be affected by the previous working set
        d = DAQPBase.Model()
        DAQPBase.setup(d,H,f,A,bu,bl,sense; primal_start=xopt)
        for i in 1:2
            _,fd,efd,_ = DAQPBase.solve(d)
            @test efd == DAQPBase.OPTIMAL
            @test abs(fd-fopt) < tolf
        end
    end
end

@testset "BnB suboptimality w.r.t. reported objective" begin
    # x = [b, z, y], b binary, z >= max(0, b-0.6)
    # J = 0.5b^2 - 0.6b + 0.5δz^2 + z + 0.5y^2 + py => J(b=0) = -0.5p^2, J(b=1) ≈ 0.3-0.5p^2
    # 0.5f'H⁻¹f ≈ 0.5/δ is much larger than |J|, which must not affect the tolerances
    δ = 1e-4
    A = [1.0 -1.0 0.0]
    bu = [1.0, 1e30, 1e30, 0.6]
    bl = [0.0, 0.0, -1e30, -1e30]
    sense = Cint[DAQPBase.BINARY, 0, 0, 0]
    for p in (0.0, 1.0), rel in (0.0, 1e-3, 0.5)
        H = Diagonal([1.0, δ, 1.0])
        f = [-0.6, 1.0, p]
        s = settings(DAQPBase.Model(), Dict(:rel_subopt => rel))
        x,fval,ef,_ = quadprog(Matrix(H),f,A,bu,bl,sense; settings=s)
        @test ef == DAQPBase.OPTIMAL
        @test abs(x[1]) < 1e-6
        @test abs(fval+0.5p^2) < 1e-6
    end
    # fval_bound refers to the reported objective
    H, f = [1.0 0 0; 0 δ 0; 0 0 1.0], [-0.6, 1.0, 1.0]
    for (fb, ef_exp) in ((-0.4, DAQPBase.OPTIMAL), (-0.6, DAQPBase.INFEASIBLE))
        s = settings(DAQPBase.Model(), Dict(:fval_bound => fb))
        x,fval,ef,_ = quadprog(H,f,A,bu,bl,sense; settings=s)
        @test ef == ef_exp
        ef == DAQPBase.OPTIMAL && @test abs(fval+0.5) < 1e-6
    end
    # ... also when equality elimination removes a part of the objective (w = 3 adds 4.5)
    He = Matrix(Diagonal([1.0, δ, 1.0, 1.0]))
    fe = [-0.6, 1.0, 1.0, 0.0]
    Ae = [1.0 -1.0 0.0 0.0; 0.0 0.0 0.0 1.0]
    bue, ble = [1.0, 1e30, 1e30, 1e30, 0.6, 3.0], [0.0, 0.0, -1e30, -1e30, -1e30, 3.0]
    sensee = Cint[DAQPBase.BINARY, 0, 0, 0, 0, DAQPBase.EQUALITY]
    for eqr in (-1, 1), (fb, ef_exp) in ((4.01, DAQPBase.OPTIMAL), (3.99, DAQPBase.INFEASIBLE))
        s = settings(DAQPBase.Model(), Dict(:fval_bound => fb, :eq_reduction => eqr))
        x,fval,ef,_ = quadprog(He,fe,Ae,bue,ble,sensee; settings=s)
        @test ef == ef_exp
        ef == DAQPBase.OPTIMAL && @test abs(fval-4.0) < 1e-6
    end

    # Binaries without cost (regularized by DAQP): rel_subopt is relative to J, not to
    # the regularized objective. b1+b2 >= 1, b2 = 1 => x >= 1 (J = 1), b1 = 1 => x >= 0 (J = 0)
    Hs = [2.0 0 0; 0 0 0; 0 0 0]
    As = [0.0 1.0 1.0; -1.0 0.0 1e4; -1.0 1e4 0.0]
    bus, bls = [1e4, 1, 1, 1e30, 1e4-1, 1e4], [-1e4, 0, 0, 1, -1e30, -1e30]
    senses = Cint[0, DAQPBase.BINARY, DAQPBase.BINARY, 0, 0, 0]
    for rel in (0.0, 1e-2)
        s = settings(DAQPBase.Model(), Dict(:rel_subopt => rel))
        x,fval,ef,_ = quadprog(Hs,zeros(3),As,bus,bls,senses; settings=s)
        @test ef > 0
        @test abs(fval) < 1e-6
    end

    # Random MIQPs: the result is within the allowed suboptimality
    Random.seed!(1234)
    for _ in 1:20
        H,f,A,bu,bl,sense = generate_test_MIQP(20,60,20,10)
        _,fopt,ef,_ = quadprog(H,f,A,bu,bl,sense)
        @test ef == DAQPBase.OPTIMAL
        for (rel,abs_) in ((1e-2,0.0), (0.0,1.0), (1e-1,1.0))
            s = settings(DAQPBase.Model(), Dict(:rel_subopt => rel, :abs_subopt => abs_))
            _,fs,efs,_ = quadprog(H,f,A,bu,bl,sense; settings=s)
            @test efs == DAQPBase.OPTIMAL
            @test fopt-1e-6 <= fs <= fopt + abs_ + rel*abs(fs) + 1e-6*(1+abs(fopt))
        end
    end
end

@testset "BnB root warm start" begin
    Random.seed!(4321)
    H,f,A,bu,bl,sense = generate_test_MIQP(20,60,20,10)
    d = DAQPBase.Model()
    DAQPBase.setup(d,H,f,A,bu,bl,sense)
    x1,f1,ef1,info1 = DAQPBase.solve(d)
    @test ef1 == DAQPBase.OPTIMAL
    # The root is warm started by the previous root working set
    x2,f2,ef2,info2 = DAQPBase.solve(d)
    @test ef2 == DAQPBase.OPTIMAL
    @test abs(f2-f1) < 1e-6*(1+abs(f1))
    @test info2.iterations < info1.iterations
    # Resetting the workspace restores a cold root
    DAQPBase.reset(d)
    x3,f3,ef3,info3 = DAQPBase.solve(d)
    @test ef3 == DAQPBase.OPTIMAL
    @test abs(f3-f1) < 1e-6*(1+abs(f1))
    @test info3.iterations == info1.iterations
end

@testset "Model interface" begin
    # Setup model and solve problem
    @test_throws ArgumentError solve!(DAQPBase.Model())
    d = DAQPBase.Model()
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa)
    setup(d,H,f,A,bupper,blower,sense)
    x,fval,exitflag,info = solve(d)
    @test norm(xref-x) < tol
    @test norm(H*x+[I(n)[1:ms,:];A]'*info.λ+f) < tol
    @test x !== d.x

    x_borrowed,fval_borrowed,exitflag_borrowed,info_borrowed = solve!(d)
    @test x_borrowed === d.x === info_borrowed.x
    @test info_borrowed.λ === d.λ
    @test norm(xref-x_borrowed) < tol
    @test fval_borrowed ≈ fval
    @test exitflag_borrowed == exitflag
    @test solve_allocations(d) == 0

    # Test access settings
    s = settings(d)
    @test s.primal_tol==1e-6
    @test s.eta_prox == -1.0
    settings(d,Dict(:primal_tol=>1e-5, :dual_tol=>1e-9))
    s = settings(d)
    @test s.primal_tol==1e-5
    @test s.eta_prox == -1.0
    settings(d,Dict(:eta_prox=>5e-8))
    @test settings(d).eta_prox == 5e-8

    # Update existing model with new problem
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa)
    update(d,H,f,A,bupper,blower,sense)
    x,fval,exitflag,info = solve(d)
    @test norm(xref-x) < tol
    DAQPBase.delete!(d); # Test manually running destructor
end

@testset "C LDP interface" begin
    # Setup model and solve problem
    n = 10; m = 50; ms = 5; nAct =0;
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa)
    p=DAQPBase.setup_c_workspace(n)
    A = A'[:,:] # since row major...
    DAQPBase.init_c_workspace_ldp(p,A,bupper,blower,sense;max_radius=1e30)
    @test isfeasible(p,m,ms)
    buold = bupper[1]
    bupper[1] = -1e30 #Make trivially infeasible
    @test !isfeasible(p,m,ms;validate=true)
    bupper[1] = buold;
    settings(p,Dict(:iter_limit => 1))
    @test !isfeasible(p,m,ms;validate=false)
    settings(p,Dict(:iter_limit => 1e4))
    @test isfeasible(p,m,ms;validate=false)

    work = unsafe_load(Ptr{DAQPBase.Workspace}(p));
    @test work.n == n
    DAQPBase.free_c_workspace(p)
end

@testset "Individual soft weights" begin
    H = reshape([1.0], 1, 1)
    f = [-10.0]
    A = zeros(0, 1)
    bupper = [0.0]
    blower = [-1e30]
    sense = Cint[DAQPBase.SOFT]
    d = DAQPBase.Model()
    DAQPBase.settings(d, Dict(:rho_soft => 0.5, :w_soft => 2.0))
    DAQPBase.setup(d, H, f, A, bupper, blower, sense)

    x, _, exitflag, info = DAQPBase.solve(d)
    @test exitflag == 2
    @test x[1] ≈ 8/3 atol=1e-10
    @test info.λ[1] ≈ 22/3 atol=1e-10

    DAQPBase.settings(d, Dict(:w_soft => 3.0))
    x, _, exitflag, _ = DAQPBase.solve(d)
    @test exitflag == 2
    @test x[1] ≈ 7/3 atol=1e-10
    DAQPBase.settings(d, Dict(:w_soft => 2.0))
    x, _, exitflag, _ = DAQPBase.solve(d)
    @test exitflag == 2
    @test x[1] ≈ 8/3 atol=1e-10

    # First-time allocation after a solve must invalidate the factorization.
    DAQPBase.soft_weights(d; rho_u=[0.1])
    x, _, exitflag, info = DAQPBase.solve(d)
    @test exitflag == 2
    @test x[1] ≈ 8/11 atol=1e-10
    @test info.λ[1] ≈ 102/11 atol=1e-10

    # The same applies to later updates of an allocated weight array.
    DAQPBase.soft_weights(d; rho_u=[0.2])
    x, _, exitflag, info = DAQPBase.solve(d)
    @test exitflag == 2
    @test x[1] ≈ 4/3 atol=1e-10
    @test info.λ[1] ≈ 26/3 atol=1e-10

    @test_throws DimensionMismatch DAQPBase.soft_weights(d; rho_u=[0.1, 0.2])

    # Code generation must retain the individual weight arrays.
    srcdir = tempname()
    DAQPBase.codegen(d, dir=srcdir)
    generated = read(joinpath(srcdir, "daqp_workspace.c"), String)
    @test occursin("c_float daqp_rho_us[1]", generated)
    @test occursin("daqp_rho_ls, daqp_rho_us, daqp_w_ls, daqp_w_us", generated)
    rm(srcdir, recursive=true)
end

@testset "Soft constraints with hard infeasibility" begin
    # Hard-infeasible QPs whose singular direction carries rounding on soft rows with free
    # slacks: those rows must not block the direction (removing them made DAQP cycle).
    # Pairs of soft rows contradict each other, so the slacks are needed at the optimum.
    function soft_miqp(n,m,ms,nb,nsoft)
        H,f,A,bu,bl,s = generate_test_MIQP(n,m,ms,nb)
        rows = ms .+ randperm(m-ms-1)[1:nsoft] .+ 1 # (not the cardinality row ms+1)
        for (j,r) in enumerate(rows)
            s[r] |= DAQPBase.SOFT
            bu[r] = 3*randn(); bl[r] = rand() < 0.5 ? -1e30 : bu[r] - 2*rand()
            if iseven(j)
                r0 = rows[j-1]; A[r-ms,:] = -A[r0-ms,:]
                bu[r] = -bu[r0] - 0.5 - 2*rand(); bl[r] = -1e30
            end
        end
        return H,f,A,bu,bl,s
    end
    Random.seed!(20005)
    local prob
    for _ in 1:83; prob = soft_miqp(20,60,20,10,5); end
    H,f,A,bu,bl,s = prob
    nb = 10
    exitflags = Int[]
    for c in 0:(2^nb-1) # every fixation of the binaries
        bu2, bl2, s2 = copy(bu), copy(bl), copy(s)
        for k in 1:nb
            bu2[k] = bl2[k] = (c>>(k-1))&1
            s2[k] = DAQPBase.EQUALITY
        end
        push!(exitflags, quadprog(H,f,A,bu2,bl2,s2)[3])
    end
    @test all(in((1, 2, -1)), exitflags)
    @test any(==(-1), exitflags) && any(==(2), exitflags)
    # (the leaf that cycled before the fix)
    opt = [0,0,1,1,0,1,1,0,0,0]
    @test exitflags[1+sum(opt[k]<<(k-1) for k in 1:nb)] == -1
end

@testset "Code generation" begin
    n = 5; m = 5; ms = 5; nAct =2;
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa)
    sense[1] = DAQPBase.BINARY
    d = DAQPBase.Model()
    DAQPBase.setup(d,H,f,A,bupper,blower,sense)
    srcdir = tempname();
    DAQPBase.codegen(d,dir=srcdir,src=true)
    src = [f for f in readdir(srcdir) if last(f,1) == "c"]
    if(!isnothing(Sys.which("gcc")))
        testlib = "daqptestlib."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib $src`; dir=srcdir))
        @test isfile(joinpath(srcdir,testlib))
    end
    rm(srcdir,recursive=true)

    # Try to also get global source...
    try
        DAQPBase.codegen(d,dir=srcdir,src=true)
        @test isfile(joinpath(srcdir,"daqp.c"))
        rm(srcdir,recursive=true)
    catch
    end

    # Test special case with diagonal H
    d = DAQPBase.Model()
    DAQPBase.setup(d,diagm(5*ones(n)),f,A,bupper,blower,sense)
    srcdir = tempname();
    DAQPBase.codegen(d,dir=srcdir,src=true)
    src = [f for f in readdir(srcdir) if last(f,1) == "c"]
    if(!isnothing(Sys.which("gcc")))
        testlib = "daqptestlib."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib $src`; dir=srcdir))
        @test isfile(joinpath(srcdir,testlib))
    end
    rm(srcdir,recursive=true)
end

@testset "Hierarchical QP" begin
    A = [1.0 1 1; 1 -1 0; 3 1 -1]
    bu = [ones(3);1;0.5;20]
    bl = [-ones(3);-1e30;0.5;10]
    sense = zeros(Cint,6)
    xref = [1; 0.5; -1]
    d = DAQPBase.Model()
    DAQPBase.setup(d,zeros(0,0),zeros(0),A,bu,bl,sense;break_points = [3;4;5;6])
    x,fval,exitflag,info = solve(d)
    @test norm(xref-x) < tol

    # Test codegen
    srcdir = tempname();
    DAQPBase.codegen(d,dir=srcdir,src=true)
    src = [f for f in readdir(srcdir) if last(f,1) == "c"]

    if(!isnothing(Sys.which("gcc")))
        testlib = "daqptestlib."* Base.Libc.Libdl.dlext
        run(Cmd(`gcc -lm -fPIC -O3 -msse3 -xc -shared -o $testlib $src`; dir=srcdir))
        @test isfile(joinpath(srcdir,testlib))
        global templib = joinpath(srcdir,testlib)
        daqp_work_ptr = cglobal((:daqp_work,templib),DAQPBase.Workspace)
        ws = unsafe_load(daqp_work_ptr)

        # Setup correct LDP
        dupper = unsafe_wrap(Vector{Cdouble}, ws.dupper, ws.m, own=false)
        dlower = unsafe_wrap(Vector{Cdouble}, ws.dlower, ws.m, own=false)
        sense = unsafe_wrap(Vector{Cint}, ws.sense, ws.m, own=false)
        Anorm = [ones(3);[norm(A[i,:],2) for i in 1:size(A,2)]]
        dupper .= bu ./ Anorm
        dlower .= bl ./ Anorm

        # Solve
        lambda = zeros(ws.m)
        exitflag = ccall((:daqp_hiqp,templib),Cint,(Ptr{DAQPBase.Workspace},Ptr{Cdouble}),daqp_work_ptr,lambda);
        ccall((:ldp2qp_solution,templib),Cvoid,(Ptr{DAQPBase.Workspace},),daqp_work_ptr);
        xgen = copy(unsafe_wrap(Vector{Cdouble}, ws.x, ws.n, own=false))
        @test norm(xref-xgen) < tol
    end

    # Degenerate
    H = [10.5 4.0 2.0; 4.0 5.5 0.5; 2.0 0.5 2.0]
    f = [-53.0; -30; -11.5]
    A = [1.0 0 0; 1 1 0; 0 0 0; 1 0 0];
    bu = [3*ones(3);7.5;7.5;5.0;10.0]
    bl = [-3*ones(3);4.5;4.5;2;7]
    sense = zeros(Cint,7)
    sense[6] = 4
    d = DAQPBase.Model()
    DAQPBase.setup(d,zeros(0,0),zeros(0),A,bu,bl,sense;break_points = Cint.([3;5;7]))
    x,fval,exitflag,info = solve(d)
    @test exitflag > 0

    # Degenerate #2
    A = [1.0 0; 1 0; 0 1]
    bu = [4.0;8;1]
    bl = [4.0;8;1]
    sense = zeros(Cint,3)
    d = DAQPBase.Model()
    DAQPBase.setup(d,zeros(0,0),zeros(0),A,bu,bl,sense;break_points = [0,2,3])
    x,fval,exitflag,info = solve(d)
    @test norm([6.0;1]-x) < tol

end

# Only daqp_hiqp can handle a hierarchy
@testset "Hierarchical dispatch guard" begin
    A = [1.0 1 1; 1 -1 0; 3 1 -1]
    bu = [ones(3);1;0.5;20]
    bl = [-ones(3);-1e30;0.5;10]
    sense = zeros(Cint,6)
    Hsing = [1.0 0 0; 0 1 0; 0 0 0]
    Hpd   = [2.0 0 0; 0 2 0; 0 0 2]
    bps   = [3;4;5;6]

    # Rejected up front, before any solve is attempted
    d = DAQPBase.Model()
    exitflag,_ = DAQPBase.setup(d,Hsing,zeros(3),A,bu,bl,sense;break_points = bps)
    @test exitflag == DAQPBase.UNSUPPORTED
    @test !d.has_model

    # A hierarchy with a positive definite Hessian is unaffected
    d = DAQPBase.Model()
    exitflag,_ = DAQPBase.setup(d,Hpd,zeros(3),A,bu,bl,sense;break_points = bps)
    @test exitflag >= 0
    x,fval,exitflag,info = solve(d)
    @test exitflag > 0
    @test info.nodes == 1

    # An update that turns the Hessian singular must report it too. Nothing
    # downstream re-checks, so the caller is expected to act on the flag
    # rather than solve a workspace that was rejected.
    @test DAQPBase.update(d,Hsing,nothing,nothing,nothing,nothing) == DAQPBase.UNSUPPORTED

    # The rejection must leave nh/break_points intact -- they outlive the
    # solve (later solves, codegen), so nothing may overwrite them on the way.
    srcdir = tempname()
    DAQPBase.codegen(d,dir=srcdir)
    @test occursin("DAQP_HIERARCHICAL", read(joinpath(srcdir,"daqp_workspace.h"),String))
    @test occursin("break_points[4]", read(joinpath(srcdir,"daqp_workspace.c"),String))
    rm(srcdir,recursive=true)

    # A hierarchy paired with a non-symmetric AVI is rejected the same way
    d = DAQPBase.Model()
    Hns = [2.0 1 0; -1 2 0; 0 0 2]
    exitflag,_ = DAQPBase.setup(d,Hns,zeros(3),A,bu,bl,sense;break_points = bps, is_avi=true)
    @test exitflag == DAQPBase.UNSUPPORTED
    @test !d.has_model
end

@testset "Hierarchical re-solve" begin
    # A solve shifts the bounds of the soft levels, so an update is needed
    # before the next solve, which is then warm started
    Random.seed!(1)
    n, mh, ml, nl = 10, 3, 3, 2
    m = mh+nl*ml
    L = randn(n,n); H = L'L/n + I; f = randn(n)
    A = randn(m,n); x0 = randn(n)
    bu = A*x0 .+ 0.5rand(m); bl = A*x0 .- 0.5rand(m)
    bu[mh+1:end] .= A[mh+1:end,:]*randn(n) .+ 0.05 # Conflicting soft levels
    bl[mh+1:end] .= bu[mh+1:end] .- 0.1
    bps = Cint.(mh .+ (0:nl) .* ml)
    d = DAQPBase.Model()
    DAQPBase.setup(d,H,f,A,bu,bl,zeros(Cint,m);break_points=bps)
    x1,_,ef1,_ = DAQPBase.solve(d); x1 = copy(x1)
    @test ef1 > 0
    _,_,ef2,_ = DAQPBase.solve(d)
    @test ef2 == DAQPBase.UNSUPPORTED
    DAQPBase.update(d,nothing,nothing,nothing,nothing,nothing)
    x3,_,ef3,_ = DAQPBase.solve(d)
    @test ef3 > 0
    @test norm(x3-x1) < 1e-8*(1+norm(x1))

    # Linearly dependent equalities in a soft level are resolved by slacks:
    # x1+x2 = 1 and 2(x1+x2) = 4 are equally weighted after normalization
    A = [1.0 1; 2 2]
    bu = [10.0;10;1;4]
    bl = [-10.0;-10;1;4]
    d = DAQPBase.Model()
    DAQPBase.setup(d,Matrix{Float64}(I,2,2),zeros(2),A,bu,bl,zeros(Cint,4);break_points=Cint[2;4])
    x,_,ef,_ = DAQPBase.solve(d)
    @test ef > 0
    @test norm(x-[0.75;0.75]) < 1e-4
    # The equalities are restored by the update
    DAQPBase.update(d,nothing,nothing,nothing,nothing,nothing)
    x,_,ef,_ = DAQPBase.solve(d)
    @test ef > 0
    @test norm(x-[0.75;0.75]) < 1e-4
end

@testset "Trivial infeasible" begin
    H = [6.837677669279314 1.3993262799977795 1.9781574256330445 0.7988389688453156;
         1.3993262799977795 4.91607513347457 0.8347008717503388 0.964319980996552;
         1.9781574256330445 0.8347008717503388 5.6186371819867755 0.23421356059787485;
         0.7988389688453156 0.964319980996552 0.23421356059787485 5.512564828518534]
    f = [-0.9018168388545096, 1.3888380439021342, -3.2050167583822065, 6.2604158413126205]

    A = [0.0 0.0 0.0 0.0;
         1.0 0.0 1.0 0.0;
         0.0 0.0 0.0 0.0;
         -1.0 0.0 -1.0 0.0;
         1.0 0.0 1.0 0.0;
         0.5 1.0 0.5 1.0;
         -1.0 0.0 -1.0 0.0;
         -0.5 -1.0 -0.5 -1.0;
         1.0 0.0 0.0 0.0;
         -1.0 0.0 0.0 0.0;
         0.0 1.0 0.0 0.0;
         0.0 -1.0 0.0 0.0;
         0.0 0.0 1.0 0.0;
         0.0 0.0 -1.0 0.0;
         0.0 0.0 0.0 1.0;
         0.0 0.0 0.0 -1.0]
    b = [2.2693082025353517, 1.3445735938597536, -0.2693082025353519, 0.6554264061402464, 2.2330893356345, 1.172286796929877, -0.23308933563449985, 0.8277132030701232, 1.0, 0.5, 1.0, 0.5, 0.5, 2.0, 0.5, 2.0]

    d = DAQPBase.Model()

    exitflag,_ = DAQPBase.setup(d,H,f,A,b,Float64[],zeros(Cint, length(b)))
    @test exitflag == -1
    _, _, exitflag, _ = DAQPBase.solve(d)
    @test exitflag < 0
end

@testset "Zero row becomes nonzero after update" begin
    # A zero constraint row is ignored at setup, but must be enforced again
    # (or detected as infeasible) after an update
    H, f = [1.0 0; 0 1], [-7.0, -7]
    d = DAQPBase.Model()
    DAQPBase.setup(d,H,f,[0.0 0.0],[25.0],[-1e30],zeros(Cint,1))
    x, _, exitflag, _ = DAQPBase.solve(d)
    @test exitflag == 1 && x ≈ [7.0, 7.0]

    # Nonzero row: the constraint is active at the solution
    DAQPBase.update(d,[0.25 -0.25; -0.25 1.25],[-7.0, 0],[56.0 14.0],[-220.0],[-1e30])
    x, _, exitflag, _ = DAQPBase.solve(d)
    @test exitflag == 1
    @test 56*x[1]+14*x[2] ≤ -220 + 1e-6

    # Zero row with bounds that exclude 0: infeasible
    d = DAQPBase.Model()
    DAQPBase.setup(d,H,f,[0.0 0.0],[25.0],[-1e30],zeros(Cint,1))
    exitflag = DAQPBase.update(d,nothing,nothing,nothing,[-220.0],[-1e30])
    @test exitflag == -1
end

@testset "Affine variational inequality" begin
    for _ in 1:10
        n = 100; m = 500
        xref,H,f,A,b = generate_test_avi(n,m);
        # C api
        x,λ,info = DAQPBase.avi(H,f,A,b);
        @test norm(xref-x) < tol;

        # Pure Julia implemenetation
        x,fval,exitflag,info = DAQPBase.solve_avi_jl(H,f,A,b);
        @test norm(xref-x) < tol;

        # With setup
        d = DAQPBase.Model()
        DAQPBase.setup(d,H,f,A,b;is_avi=true)
        x,fval,exitflag,info = solve(d)
        @test norm(xref-x) < tol;
        x,fval,exitflag,info = solve(d)
        # Warm started at the solution => solved by the KKT shortcut
        @test info.iterations == 1 && info.nodes == 0
        @test norm(xref-x) < tol;
    end

    # Test avi interface by passing settings
    xref,H,f,A,b = generate_test_avi(n,m)
    s = settings(DAQPBase.Model(), Dict(:iter_limit => 1))
    _,_,exitflag,info = DAQPBase.avi(H,f,A,b; settings=s)
    @test exitflag == DAQPBase.ITERLIMIT
    @test info.nodes == 1

    # Test that update does not cause a segfault for AVIs
    n = 10; m = 50
    xref,H,f,A,b = generate_test_avi(n,m);
    d = DAQPBase.Model()
    DAQPBase.setup(d,H,f,A,b;is_avi=true)
    x,fval,exitflag,info = solve(d)
    @test exitflag > 0
    update(d,nothing,-f,nothing,nothing,nothing)
    GC.gc(); GC.gc(); GC.gc() # Force GC to expose stale pointer bugs
    x2,fval2,exitflag2,info2 = solve(d)
    @test exitflag2 > 0
end

@testset "Prefactorized Hessian" begin
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa);
    C = cholesky(H)
    # Quadprog API
    x,fval,exitflag,info = quadprog(C,f,A,bupper,blower,sense)
    @test norm(xref-x) < tol;

    # Test Model API
    d = DAQPBase.Model()
    setup(d,C,f,A,bupper,blower,sense)
    x,fval,exitflag,info = solve(d)
    @test norm(xref-x) < tol;

    # A supplied Cholesky factor certifies positive definiteness, so even a
    # positive eps_prox must not select the proximal solver.
    d_force = DAQPBase.Model()
    DAQPBase.settings(d_force, Dict(:eps_prox => 1e-3))
    setup(d_force,C,f,A,bupper,blower,sense)
    ws_force = unsafe_load(Ptr{DAQPBase.Workspace}(d_force.work))
    @test ws_force.n_prox == 0
    x_force,_,exitflag_force,_ = solve(d_force)
    @test exitflag_force == DAQPBase.OPTIMAL
    @test norm(xref-x_force) < tol

    # Test diagonal
    H = diagm(rand(n))
    C = cholesky(H)
    xref,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense)
    x,fval,exitflag,info = quadprog(C,f,A,bupper,blower,sense)
    @test norm(xref-x) < tol;

end

@testset "Setting Warm Start" begin
    # Test primal start
    d = DAQPBase.Model()
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa)
    setup(d,H,f,A,bupper,blower,sense;primal_start=xref)
    x,fval,exitflag,info = solve(d)
    @test norm(xref-x) < tol
    @test info.iterations==1

    x,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense;primal_start=xref)
    @test norm(xref-x) < tol
    @test info.iterations==1

    # Test dual start
    λstar = info.λ
    d = DAQPBase.Model()
    setup(d,H,f,A,bupper,blower,sense;dual_start=λstar)
    x,fval,exitflag,info = solve(d)
    @test norm(xref-x) < tol
    @test info.iterations==1

    x,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense;dual_start=λstar)
    @test norm(xref-x) < tol
    @test info.iterations==1

    # Ensure solver recovers from degenerate starting point
    d = DAQPBase.Model()
    H,f = [1.0 0; 0 1.0], zeros(2);
    b = [1.0;1.0;2]
    A = ones(1,2);
    setup(d,H,f,A,b;primal_start=[1.0;1.0])
    x,fval,exitflag,info = solve(d)
    @test norm(x-zeros(2)) < tol;

    # Test warm start for LPs (prox iters...)
    xref,f,A,bupper,blower,sense = generate_test_LP(n,m,ms);
    xcold,fval,exitflag,info_cold = linprog(f,A,bupper,blower,sense)
    xwarm,fval,exitflag,info_warm = linprog(f,A,bupper,blower,sense;primal_start = 0.95*xref)
    @test info_cold.iterations > info_warm.iterations
    @test norm(xwarm-xref) < tol

    # Test warm start for AVIs
    xref,H,f,A,b = generate_test_avi(n,m);
    xcold,fval,exitflag,info_cold = DAQPBase.avi(H,f,A,b)
    xwarm,fval,exitflag,info_warm = DAQPBase.avi(H,f,A,b;primal_start = 0.95*xref)
    @test norm(xwarm-xref) < tol

end

@testset "Time limit" begin
    # Use a large problem so the solver takes multiple iterations
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n,m,ms,nAct,kappa)

    # Setting a tiny time limit (1 nanosecond) should trigger TIMELIMIT exit
    s = settings(DAQPBase.Model(), Dict(:time_limit => 1e-9))
    x,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense; settings=s)
    @test exitflag == DAQPBase.TIMELIMIT

    # Setting a generous time limit should allow the solver to find the optimum
    s = settings(DAQPBase.Model(), Dict(:time_limit => 100.0))
    x,fval,exitflag,info = quadprog(H,f,A,bupper,blower,sense; settings=s)
    @test exitflag == DAQPBase.OPTIMAL
    @test norm(xref-x) < tol

    # Node relaxations in BnB can each finish before the inner solver's
    # periodic timer check. The tree-level check must still enforce the limit.
    rng_bnb = Xoshiro(1)
    nt, nbt, mt = 30, 14, 6
    Qt = randn(rng_bnb, nt, nt)
    Ht = Matrix(Qt' * Qt / nt + 0.2I)
    target = 0.15 .+ 0.7rand(rng_bnb, nt)
    ft = -Ht * target
    At = zeros(mt, nt)
    for row in 1:mt
        At[row, 1:nbt] .= 0.2 .+ rand(rng_bnb, nbt)
        At[row, nbt+1:end] .= 0.1randn(rng_bnb, nt - nbt)
    end
    center = At * target
    width = 0.15 .+ 0.15rand(rng_bnb, mt)
    but = vcat(ones(nbt), fill(2.0, nt - nbt), center + width)
    blt = vcat(zeros(nbt), fill(-2.0, nt - nbt), center - width)
    st = vcat(fill(Cint(DAQPBase.BINARY), nbt), zeros(Cint, nt - nbt + mt))
    _, fopt, exitflag, _ = quadprog(Ht, ft, At, but, blt, st)
    @test exitflag == DAQPBase.OPTIMAL
    s = settings(DAQPBase.Model(), Dict(:time_limit => 1e-9))
    x, fval, exitflag, info = quadprog(Ht, ft, At, but, blt, st; settings=s)
    # An integer-feasible solution has been found before the limit, and the
    # best one is returned
    @test exitflag == DAQPBase.FEASIBLE
    @test info.status == :Feasible
    @test info.nodes <= 32
    @test all(min.(abs.(x[1:nbt]), abs.(x[1:nbt] .- 1)) .< 1e-6)
    @test all(blt[1:nt] .- 1e-6 .<= x .<= but[1:nt] .+ 1e-6)
    @test all(blt[nt+1:end] .- 1e-6 .<= At * x .<= but[nt+1:end] .+ 1e-6)
    @test abs(fval - (0.5 * dot(x, Ht, x) + dot(ft, x))) < 1e-6
    @test fval >= fopt - 1e-6

    # Without an integer-feasible solution at the limit, TIMELIMIT is returned
    # (every binary variable is fractional at the root, and the first leaf of
    # the tree is at depth nn)
    nn = 40
    _, _, exitflag, info = quadprog(Matrix(1.0I, nn, nn), fill(-0.5, nn), ones(1, nn),
        vcat(ones(nn), 0.4nn), vcat(zeros(nn), -1e30),
        vcat(fill(Cint(DAQPBase.BINARY), nn), Cint[0]); settings=s)
    @test exitflag == DAQPBase.TIMELIMIT
    @test info.nodes <= 32
end

@testset "Semi-proximal method" begin
    # --- PD Hessian: n_prox must be 0, result matches eps_prox=0 solve ---
    n2 = 5; m2 = 20; ms2 = 5; nAct2 = 4
    xref,H,f,A,bupper,blower,sense = generate_test_QP(n2,m2,ms2,nAct2,1e2)

    # Reference (no proximal)
    xref2,fval_ref,ef_ref,_ = quadprog(H,f,A,bupper,blower,sense)
    @test ef_ref == DAQPBase.OPTIMAL

    # With eps_prox < 0, automatic mode leaves a PD Hessian unshifted.
    s_prox = settings(DAQPBase.Model(), Dict(:eps_prox => -1e-4))
    x_prox,_,ef_prox,_ = quadprog(H,f,A,bupper,blower,sense; settings=s_prox)
    @test ef_prox == DAQPBase.OPTIMAL
    @test norm(xref2 - x_prox) < tol

    # Check that the Workspace struct layout is correct by reading n_prox via
    # unsafe_load -- it must be 0 for a PD Hessian (no regularisation needed).
    d = DAQPBase.Model()
    DAQPBase.settings(d, Dict(:eps_prox => -1e-4))
    DAQPBase.setup(d, H, f, A, bupper, blower, sense)
    p = d.work  # raw workspace pointer (Ptr{Cvoid})
    ws = unsafe_load(Ptr{DAQPBase.Workspace}(p))
    @test ws.n_prox == 0

    # A dense, ill-conditioned but positive-definite Hessian must not be
    # mistaken for a singular one merely because its pivot ratio is below
    # sqrt(zero_tol). This is representative of condensed MPC Hessians.
    Q_ill = [1.0 1.0; -1.0 1.0] / sqrt(2.0)
    H_ill = Q_ill' * Diagonal([1.0, 1e-7]) * Q_ill
    d_ill = DAQPBase.Model()
    DAQPBase.setup(d_ill, H_ill, zeros(2), zeros(0, 2), ones(2),
                   -ones(2), zeros(Cint, 2))
    ws_ill = unsafe_load(Ptr{DAQPBase.Workspace}(d_ill.work))
    @test ws_ill.n_prox == 0
    _,_,ef_ill,_ = DAQPBase.solve(d_ill)
    @test ef_ill == DAQPBase.OPTIMAL

    # --- Rank-1 Hessian: x2 direction is singular -> n_prox == 1 ---
    H_sing = [1.0 0.0; 0.0 0.0]
    f_sing = [1.0; 1.0]
    A_sing = zeros(0, 2)
    bu_sing = [2.0; 2.0]
    bl_sing = [-2.0; -2.0]
    sense_sing = zeros(Cint, 2)

    d2 = DAQPBase.Model()
    DAQPBase.settings(d2, Dict(:eps_prox => -1e-3))
    DAQPBase.setup(d2, H_sing, f_sing, A_sing, bu_sing, bl_sing, sense_sing)
    ws2 = unsafe_load(Ptr{DAQPBase.Workspace}(d2.work))
    @test ws2.n_prox == 1   # only x2 direction needed regularisation

    x2,_,ef2,_ = DAQPBase.solve(d2)
    @test ef2 == DAQPBase.OPTIMAL
    @test abs(x2[1] - (-1.0)) < tol   # x1* = -1
    @test abs(x2[2] - (-2.0)) < tol   # x2* = -2 (lower bound)

    # --- Dense singular Hessian: use a full shift, not failed pivots only ---
    #
    # For H = 11', shifting only the failed second and third Cholesky
    # pivots leaves the regularized Hessian badly conditioned because those
    # coordinate axes are poorly aligned with null(H).  Dense singular
    # Hessians must therefore fall back to H + eps*I.
    H_dense = ones(3, 3)
    x_dense_ref = [1.0; -1.0; 0.5]
    lambda_dense = [0.5; 0.75; 1.0]
    f_dense = -H_dense*x_dense_ref-lambda_dense
    A_dense = zeros(0, 3)
    bu_dense = copy(x_dense_ref)
    bl_dense = x_dense_ref .- 1.0
    sense_dense = zeros(Cint, 3)

    d_dense = DAQPBase.Model()
    DAQPBase.settings(d_dense, Dict(:eps_prox => -1e-8))
    DAQPBase.setup(d_dense, H_dense, f_dense, A_dense, bu_dense, bl_dense,
                   sense_dense)
    ws_dense = unsafe_load(Ptr{DAQPBase.Workspace}(d_dense.work))
    @test ws_dense.n_prox == 3

    # The factorization regularization is a numerical property and must not
    # change when only the requested feasibility tolerance changes.
    d_dense_loose = DAQPBase.Model()
    DAQPBase.settings(d_dense_loose,
                      Dict(:eps_prox => -1e-8, :primal_tol => 1e-3))
    DAQPBase.setup(d_dense_loose, H_dense, f_dense, A_dense, bu_dense,
                   bl_dense, sense_dense)
    x_dense,_,ef_dense,_ = DAQPBase.solve(d_dense)
    x_dense_loose,_,ef_dense_loose,_ = DAQPBase.solve(d_dense_loose)
    @test ef_dense == DAQPBase.OPTIMAL
    @test ef_dense_loose == DAQPBase.OPTIMAL
    @test norm(x_dense-x_dense_ref, Inf) < tol
    @test norm(x_dense_loose-x_dense, Inf) < tol

    # --- Singular quadratic with no linear term still needs proximal v ---
    H_no_f = [1.0 0.0; 0.0 0.0]
    f_no_f = Float64[]
    A_no_f = zeros(0, 2)
    bu_no_f = [2.0; 2.0]
    bl_no_f = [-2.0; 1.0]
    sense_no_f = zeros(Cint, 2)
    x_no_f,_,ef_no_f,_ = quadprog(
        H_no_f, f_no_f, A_no_f, bu_no_f, bl_no_f, sense_no_f)
    @test ef_no_f == DAQPBase.OPTIMAL
    @test norm(x_no_f-[0.0; 1.0], Inf) < tol

    # --- Zero Hessian: all directions singular -> n_prox == n ---
    n3 = 3
    H_zero = zeros(n3, n3)
    f_zero = ones(n3)
    A_zero = zeros(0, n3)
    bu_zero =  5.0*ones(n3)
    bl_zero = -5.0*ones(n3)
    sense_zero = zeros(Cint, n3)

    d3 = DAQPBase.Model()
    DAQPBase.settings(d3, Dict(:eps_prox => -1e-2))
    DAQPBase.setup(d3, H_zero, f_zero, A_zero, bu_zero, bl_zero, sense_zero)
    ws3 = unsafe_load(Ptr{DAQPBase.Workspace}(d3.work))
    @test ws3.n_prox == n3

    x3,_,ef3,_ = DAQPBase.solve(d3)
    @test ef3 > 0
    @test norm(x3 .- (-5.0)) < tol  # all at lower bound
end

@testset "Proximal steps across changing faces" begin
    # A large positive eigenvalue sets the numerical regularization scale,
    # while the small linear cost drives a long path through the nullspace.
    # Prescribe a unique optimum with positive multipliers on 40 independent
    # bounds/rows; the other rows are strictly slack there.
    rng = MersenneTwister(2026)
    n_face = 40
    H_face = diagm(vcat(1e5, zeros(n_face-1)))
    x_face = 100 .* randn(rng, n_face)
    A_face = randn(rng, 120, n_face)
    A_face ./= sqrt.(sum(abs2, A_face; dims=2))
    multipliers = 1e-3 .* (1 .+ rand(rng, n_face-1))
    f_face = -H_face*x_face - A_face[1:n_face-1, :]'*multipliers
    f_face[3] -= 1e-3
    bu_face = vcat(fill(1e4, n_face), A_face*x_face)
    bu_face[3] = x_face[3]
    bu_face[2n_face:end] .+= 1 .+ 9 .* rand(rng, 120-n_face+1)
    bl_face = fill(-1e30, length(bu_face))
    sense_face = zeros(Cint, length(bu_face))
    d_face = DAQPBase.Model()
    DAQPBase.settings(d_face, Dict(:eta_prox => 1e-10, :dual_tol => 1e-9))
    DAQPBase.setup(d_face, H_face, f_face, A_face, bu_face, bl_face, sense_face)
    x, _, flag, info = DAQPBase.solve(d_face)
    @test flag == DAQPBase.OPTIMAL
    @test norm(x-x_face, Inf) < 1e-3
    @test maximum(vcat(x, A_face*x)-bu_face) < 1e-6
    @test norm(H_face*x + f_face + info.λ[1:n_face] +
               A_face'*info.λ[n_face+1:end], Inf) < 1e-6
    @test maximum(abs.(info.λ .* (vcat(x, A_face*x)-bu_face))) < 1e-6
    # Re-solving also checks that projection scratch preserves the workspace.
    x_repeat, _, flag_repeat, _ = DAQPBase.solve(d_face)
    @test flag_repeat == DAQPBase.OPTIMAL
    @test norm(x_repeat-x_face, Inf) < 1e-3

    # Rotate the positive eigendirection so the same prescribed optimum also
    # exercises dense Rinv and normalized simple bounds during face changes.
    positive_direction = normalize(randn(rng, n_face))
    H_dense_face = 1e5 .* (positive_direction*positive_direction')
    f_dense_face = -H_dense_face*x_face - A_face[1:n_face-1, :]'*multipliers
    f_dense_face[3] -= 1e-3
    dense_settings = settings(DAQPBase.Model(),
                             Dict(:eta_prox => 1e-10, :dual_tol => 1e-9))
    x_dense, _, flag_dense, info_dense = quadprog(
        H_dense_face, f_dense_face, A_face, bu_face, bl_face, sense_face;
        settings=dense_settings)
    @test flag_dense == DAQPBase.OPTIMAL
    @test norm(x_dense-x_face, Inf) < 1e-3
    @test maximum(vcat(x_dense, A_face*x_dense)-bu_face) < 1e-6
    @test norm(H_dense_face*x_dense + f_dense_face + info_dense.λ[1:n_face] +
               A_face'*info_dense.λ[n_face+1:end], Inf) < 1e-6
    @test maximum(abs.(info_dense.λ .* (vcat(x_dense, A_face*x_dense)-bu_face))) < 1e-6
end

@testset "Equality elimination update dispatch" begin
    n_eq_test = 10
    neq_test = 6
    H_eq_test = Matrix{Float64}(I, n_eq_test, n_eq_test)
    A_eq_test = [Matrix{Float64}(I, n_eq_test, n_eq_test)[1:neq_test, :];
                 ones(1, n_eq_test)]
    bu_eq_test = vcat(fill(10.0, n_eq_test), zeros(neq_test), 10.0)
    bl_eq_test = vcat(fill(-10.0, n_eq_test), zeros(neq_test), -10.0)
    sense_eq_test = vcat(zeros(Cint, n_eq_test),
                         fill(Cint(DAQPBase.EQUALITY), neq_test), Cint(0))

    d_eq_test = DAQPBase.Model()
    qp_eq_test = DAQPBase.QPj(H_eq_test, zeros(n_eq_test), A_eq_test,
                              bu_eq_test, bl_eq_test, sense_eq_test)

    d_full_test = DAQPBase.Model()
    DAQPBase.settings(d_full_test, Dict(:eq_reduction => DAQPBase.DAQP_EQ_REDUCTION_OFF))
    setup_full_flag, _ = DAQPBase.setup(d_full_test, qp_eq_test)
    @test setup_full_flag > 0
    @test unsafe_load(d_full_test.work).n == n_eq_test

    DAQPBase.settings(d_eq_test, Dict(:eq_reduction => DAQPBase.DAQP_EQ_REDUCTION_ON))
    setup_flag, _ = DAQPBase.setup(d_eq_test, qp_eq_test)
    @test setup_flag > 0
    # The equalities are eliminated, while the workspace describes the original problem
    @test unsafe_load(d_eq_test.work).eq != C_NULL
    @test unsafe_load(d_eq_test.work).n == n_eq_test

    x_eq_test, _, exitflag_eq_test, _ = DAQPBase.solve(d_eq_test)
    @test exitflag_eq_test == DAQPBase.OPTIMAL
    @test x_eq_test ≈ zeros(n_eq_test)
    @test unsafe_load(d_eq_test.work).n == n_eq_test

    bu_updated = copy(d_eq_test.qpj.bupper)
    bl_updated = copy(d_eq_test.qpj.blower)
    bu_updated[end] = 9.0
    bl_updated[end] = -9.0
    update_flag = DAQPBase.update(
        d_eq_test, nothing, nothing, nothing, bu_updated, bl_updated,
        nothing, nothing, Cint(0))
    @test update_flag == 0
    @test unsafe_load(d_eq_test.work).eq != C_NULL
end

@testset "Equality elimination workspace reuse" begin
    # A reduction only forms the equality rows of the constraints, so a
    # workspace whose result has been retrieved has to be given either a new
    # reduction or the full constraints before it can be solved again.
    Random.seed!(2024)
    n, neq, mineq = 30, 20, 40
    L = randn(n, n)
    H = L'L / n + I
    f = randn(n)
    A = randn(neq + mineq, n)
    sense = vcat(zeros(Cint, n), fill(Cint(DAQPBase.EQUALITY), neq),
                 zeros(Cint, mineq))
    bounds(xr) = (vcat(xr .+ rand(n), A[1:neq, :] * xr,
                       A[neq+1:end, :] * xr .+ 0.3rand(mineq)),
                  vcat(xr .- rand(n), A[1:neq, :] * xr, fill(-1e30, mineq)))
    bu1, bl1 = bounds(randn(n))
    bu2, bl2 = bounds(randn(n))

    xref1, fref1, eref1, _ = DAQPBase.quadprog(H, f, A, bu1, bl1, sense)
    xref2, fref2, eref2, _ = DAQPBase.quadprog(H, f, A, bu2, bl2, sense)
    @test eref1 == DAQPBase.OPTIMAL
    @test eref2 == DAQPBase.OPTIMAL

    # Solving the same workspace twice gives the same answer both times
    d = DAQPBase.Model()
    DAQPBase.settings(d, Dict(:eq_reduction => DAQPBase.DAQP_EQ_REDUCTION_ON))
    DAQPBase.setup(d, H, f, A, bu1, bl1, sense)
    x1, _, e1, _ = DAQPBase.solve(d)
    x2, fv2, e2, _ = DAQPBase.solve(d)
    @test e1 == DAQPBase.OPTIMAL && e2 == DAQPBase.OPTIMAL
    @test norm(x1 - xref1) < 1e-8
    @test norm(x2 - xref1) < 1e-8
    @test abs(fv2 - fref1) < 1e-8

    # Solving after an update of the bounds, with or without an explicit mask
    for mask in (Cint(0), DAQPBase.DAQP_UPDATE_d)
        du = DAQPBase.Model()
        DAQPBase.settings(du, Dict(:eq_reduction => DAQPBase.DAQP_EQ_REDUCTION_ON))
        DAQPBase.setup(du, H, f, A, bu1, bl1, sense)
        DAQPBase.solve(du)
        DAQPBase.update(du, nothing, nothing, nothing, bu2, bl2,
                        nothing, nothing, mask)
        xu, fvu, eu, _ = DAQPBase.solve(du)
        @test eu == DAQPBase.OPTIMAL
        @test norm(xu - xref2) < 1e-8
        @test abs(fvu - fref2) < 1e-8
    end
end

@testset "Unconstrained shortcut" begin
    H = diagm(ones(10))
    f = zeros(10)
    A = randn(10000,10)
    b = rand(10000)
    tquad = @elapsed x,fval,exitflag,info = quadprog(H,f,A,b)
    @test norm(x) < tol
    tsetup = @elapsed begin
        d = DAQPBase.Model()
        setup(d,H,f,A,b)
        x,fval,exitflag,info2 = solve(d)
        @test norm(x) < tol
    end
    @test tquad < 10*tsetup #Should be orders of magnitude faster
end

@testset "Consecutive updates with forced reduction" begin
    n, neq = 40, 16
    H = Matrix{Float64}(I,n,n); A = copy(H); f = fill(-2.0,n)
    bu = vcat(zeros(neq),ones(n-neq))
    bl = vcat(zeros(neq),fill(-1e30,n-neq))
    sense = vcat(fill(Cint(5),neq),zeros(Cint,n-neq))
    for field1 in (:A,:H,:f), field2 in (:A,:H)
        d = DAQPBase.Model()
        DAQPBase.settings(d,Dict(:eq_reduction=>1))
        DAQPBase.setup(d,H,f,A,bu,bl,sense); DAQPBase.solve(d)
        for field in (field1,field2)
            @test DAQPBase.update(d,field == :H ? H : nothing,
                field == :f ? f : nothing,field == :A ? A : nothing,
                nothing,nothing) == 0
        end
        x,value,flag,_ = DAQPBase.solve(d)
        @test flag == 1
        @test x ≈ vcat(zeros(neq),ones(n-neq)) atol=1e-8
        @test value ≈ -36.0 atol=1e-8
    end
end

@testset "Generated soft weights with equality reduction" begin
    if local_lib && !isnothing(Sys.which("gcc"))
        d = DAQPBase.Model()
        DAQPBase.settings(d,Dict(:eq_reduction=>1))
        H = Matrix{Float64}(I,2,2)
        DAQPBase.setup(d,H,[0.0,-10.0],H,[0.0,0.0],[0.0,-1e30],Cint[5,8])
        DAQPBase.soft_weights(d;rho_l=[0.0,0.2],rho_u=[0.0,0.1],
                                w_l=[0.0,3.0],w_u=[0.0,2.0])
        mktempdir() do dir
            DAQPBase.codegen(d;dir,src=true)
            library = joinpath(dir,"generated."*Base.Libc.Libdl.dlext)
            run(`gcc -shared -fPIC -I$dir $(joinpath(dir,"daqp_workspace.c")) -o $library`)
            handle = Base.Libc.Libdl.dlopen(library)
            try
                generated = Ptr{DAQPBase.Workspace}(Base.Libc.Libdl.dlsym(handle,:daqp_work))
                work = unsafe_load(generated)
                @test work.n == 1
                @test unsafe_load(work.rho_ls) ≈ 0.2
                @test unsafe_load(work.rho_us) ≈ 0.1
                @test unsafe_load(work.w_ls) ≈ 3.0
                @test unsafe_load(work.w_us) ≈ 2.0
                # Generated workspaces receive transformed bounds at runtime.
                unsafe_store!(work.dupper,-10.0)
                unsafe_store!(work.dlower,-1e30)
                flag = ccall((:daqp_ldp,DAQPBase.libdaqp),Cint,
                             (Ptr{DAQPBase.Workspace},),generated)
                x,_,runtime_flag,_ = DAQPBase.solve(d)
                @test flag == runtime_flag == 2
                @test x[2] ≈ 8/11 atol=1e-9
                @test unsafe_load(work.u)+10.0 ≈ x[2] atol=1e-9
            finally
                Base.Libc.Libdl.dlclose(handle)
            end
        end
    end
end

# Exact lexicographic reference for a hierarchy (independent of daqp_hiqp):
# each soft level is a QP with explicit slacks w >= 0 (the violations are
# weighted as in DAQP's LDP, i.e., row i is scaled by 1/sqrt(a_i H^-1 a_i')),
# and the solved levels are kept by shifting their bounds by the violations
# (with a margin of 1e-5, for problems of unit scale, since exactly tight
# bounds are degenerate). hq_reference returns nothing if a QP fails.
function hq_level_costs(x,H,A,bu,bl,bps)
    ms = length(bu)-size(A,1)
    Hi = inv(H)
    costs = zeros(length(bps))
    for i in 1:length(bu)
        a = i <= ms ? Matrix{Float64}(I,size(H,1),size(H,1))[i,:] : A[i-ms,:]
        nu = sqrt(a'*Hi*a)
        ax = a'*x
        v = ax > bu[i] ? ax-bu[i] : (ax < bl[i] ? bl[i]-ax : 0.0)
        l = findfirst(bp -> i <= bp, bps)
        costs[l] += (v/nu)^2
    end
    return costs
end
function hq_reference(H,A,bu,bl,bps)
    n = size(H,1); ms = length(bu)-size(A,1)
    Afull = [Matrix{Float64}(I,n,n)[1:ms,:]; A]
    Hi = inv(H)
    nu = [sqrt(Afull[i,:]'*Hi*Afull[i,:]) for i in 1:size(Afull,1)]
    An = Afull ./ nu; su = bu ./ nu; sl = [b < -1e29 ? -1e30 : b/nu[i] for (i,b) in enumerate(bl)]
    x = zeros(n)
    for l in 2:length(bps)
        lo, hi = bps[l-1]+1, bps[l]; p = hi-lo+1
        Hq = zeros(n+p,n+p); Hq[n+1:end,n+1:end] = I(p)
        Aq = zeros(0,n+p); buq = Float64[]; blq = Float64[]
        for i in 1:hi
            row = zeros(n+p); row[1:n] = An[i,:]
            if i < lo
                Aq = [Aq; row']; push!(buq,su[i]); push!(blq,sl[i])
            else
                row[n+i-lo+1] = -1.0; Aq = [Aq; row']; push!(buq,su[i]); push!(blq,-1e30)
                row[n+i-lo+1] = 1.0; Aq = [Aq; row']; push!(buq,1e30); push!(blq,sl[i])
            end
        end
        Aq = [Aq; zeros(p,n) Matrix{Float64}(I,p,p)]; append!(buq,fill(1e30,p)); append!(blq,zeros(p))
        z,_,ef,_ = DAQPBase.quadprog(Hq,zeros(n+p),Aq,buq,blq,zeros(Cint,length(buq)))
        ef > 0 || return nothing
        x = z[1:n]
        for i in lo:hi # Keep the violations of this level
            ax = An[i,:]'*x
            ax > su[i] && (su[i] = ax+1e-5)
            ax < sl[i] && (sl[i] = ax-1e-5)
        end
    end
    xr,_,ef,_ = DAQPBase.quadprog(H,zeros(n),An,su,sl,zeros(Cint,length(su)))
    return ef > 0 ? xr : nothing
end
# A random hierarchy: bounds and hard inequalities first, then soft levels with
# equality (fraction eqf) and one-sided tasks (scaled by sc)
function hq_problem(rng,n,nl,p;sc=1.0,loose=false,eqf=0.5)
    L = randn(rng,n,n); H = L'L/n + I
    m0 = 2; mA = m0+nl*p
    A = randn(rng,mA,n)
    bu = [ones(n); fill(0.5*sqrt(n),m0); zeros(nl*p)]
    bl = [-ones(n); fill(-1e30,m0); zeros(nl*p)]
    for i in n+m0+1:n+mA
        t = 0.7*sqrt(n)*randn(rng)
        bu[i] = t; bl[i] = rand(rng) < eqf ? t : -1e30
    end
    bps = Cint.(n+m0 .+ (0:nl).*p)
    if loose # Loose, but finite, hard constraints
        A = [A[1:m0,:]; randn(rng,2,n); A[m0+1:end,:]]
        bu = [bu[1:n+m0]; 1e6; 1e6; bu[n+m0+1:end]]; bl = [bl[1:n+m0]; -1e6; -1e6; bl[n+m0+1:end]]
        bps .+= 2
    end
    bu = [b < 1e29 ? sc*b : b for b in bu]; bl = [b > -1e29 ? sc*b : b for b in bl]
    return H,A,bu,bl,bps
end

@testset "Hierarchical QP (lexicographic optimality)" begin
    rng = MersenneTwister(3)
    nchecked, N = 0, 30
    for k in 1:N
        # Levels of inequality tasks, of mixed tasks, and of equality tasks
        n, nl, p, eqf = 8+k%5, 3+k%3, 4+k%3, (0.0,0.5,1.0)[1+k%3]
        H,A,bu,bl,bps = hq_problem(rng,n,nl,p;eqf)
        xr = hq_reference(H,A,bu,bl,bps)
        # (a small linear soft penalty does not change the solution noticeably)
        for w_soft in (0.0, 1.0)
            d = DAQPBase.Model()
            DAQPBase.settings(d,Dict(:w_soft => w_soft))
            DAQPBase.setup(d,H,zeros(n),A,bu,bl,zeros(Cint,length(bu));break_points=bps)
            x,_,ef,info = DAQPBase.solve(d); x = copy(x)
            @test ef == 1 || ef == 2 # (and not 3, which a failed level returns)
            isnothing(xr) && continue
            nchecked += w_soft == 0
            c, cr = hq_level_costs(x,H,A,bu,bl,bps), hq_level_costs(xr,H,A,bu,bl,bps)
            @test c[1] < 1e-10 # The first level is hard
            # Lexicographically no worse than the reference
            for l in eachindex(c)
                c[l] < cr[l]-1e-2*cr[l]-1e-8 && break
                @test c[l] <= cr[l]+1e-2*cr[l]+1e-8
            end
        end
    end
    @test nchecked >= 0.9*N # (the reference rarely fails)
end

@testset "Hierarchical QP (scaling, loose bounds, warm start)" begin
    rng = MersenneTwister(5)
    n, nl, p = 10, 4, 5
    H,A,bu,bl,bps = hq_problem(copy(rng),n,nl,p)
    d = DAQPBase.Model()
    DAQPBase.setup(d,H,zeros(n),A,bu,bl,zeros(Cint,length(bu));break_points=bps)
    x1,_,ef,_ = DAQPBase.solve(d); x1 = copy(x1)
    @test ef > 0
    # The solution scales with the data
    for sc in [1e-2, 1e2]
        Hs,As,bus,bls,bpss = hq_problem(copy(rng),n,nl,p;sc)
        ds = DAQPBase.Model()
        DAQPBase.setup(ds,Hs,zeros(n),As,bus,bls,zeros(Cint,length(bus));break_points=bpss)
        xs,_,efs,_ = DAQPBase.solve(ds)
        @test efs > 0
        # (up to the tolerances, the soft penalty rho_soft = 1e-6 is relative)
        @test norm(xs-sc*x1) < 1e-5*sc*(1+norm(x1))
    end
    # Loose (but finite) bounds do not affect the solution
    Hl,Al,bul,bll,bpsl = hq_problem(copy(rng),n,nl,p;loose=true)
    dl = DAQPBase.Model()
    DAQPBase.setup(dl,Hl,zeros(n),Al,bul,bll,zeros(Cint,length(bul));break_points=bpsl)
    xl,_,efl,_ = DAQPBase.solve(dl)
    @test efl > 0
    xlr = hq_reference(Hl,Al,bul,bll,bpsl)
    @test !isnothing(xlr)
    cl, clr = hq_level_costs(xl,Hl,Al,bul,bll,bpsl), hq_level_costs(xlr,Hl,Al,bul,bll,bpsl)
    for l in eachindex(cl)
        cl[l] < clr[l]-1e-2*clr[l]-1e-8 && break
        @test cl[l] <= clr[l]+1e-2*clr[l]+1e-8
    end
    # A warm re-solve gives the same solution, also for new targets
    DAQPBase.update(d,nothing,nothing,nothing,nothing,nothing)
    x2,_,ef2,_ = DAQPBase.solve(d)
    @test ef2 > 0 && norm(x2-x1) < 1e-8*(1+norm(x1))
    bu2 = copy(bu); bl2 = copy(bl)
    for i in bps[1]+1:length(bu)
        eq = bu2[i] == bl2[i]
        bu2[i] += 0.05*randn(rng)
        eq && (bl2[i] = bu2[i])
    end
    DAQPBase.update(d,nothing,nothing,nothing,bu2,bl2)
    x3,_,ef3,_ = DAQPBase.solve(d); x3 = copy(x3)
    dc = DAQPBase.Model()
    DAQPBase.setup(dc,H,zeros(n),A,bu2,bl2,zeros(Cint,length(bu2));break_points=bps)
    x4,_,ef4,_ = DAQPBase.solve(dc)
    @test ef3 > 0 && ef4 > 0 && norm(x3-x4) < 1e-6*(1+norm(x4))
end

@testset "Hierarchical QP (no degrees of freedom left)" begin
    # The first soft level fixes x, so the second one is not solved: its
    # violation is still reported (as for a solved level, in the normalized LDP)
    A = [1.0 0; 0 1; 1 1]
    bu = [1.0; 2; 4]; bl = [1.0; 2; 4]
    d = DAQPBase.Model()
    DAQPBase.setup(d,Matrix{Float64}(I,2,2),zeros(2),A,bu,bl,zeros(Cint,3);break_points=Cint[0,2,3])
    x,_,ef,info = DAQPBase.solve(d)
    @test ef > 0
    # (the soft levels are met up to the penalty: slacks ~ rho_soft*lambda)
    @test norm(x-[1;2]) < 1e-5
    @test abs(info.λ[3]-(-1/sqrt(2))) < 1e-5
end

# A hierarchy like a velocity IK of a floating-base robot with n-6 joints in
# four limbs and a torso: velocity bounds (the base is unbounded) and collision
# rows first, then foot contacts, CoM, hands, joint-limit avoidance (one-sided
# rows on single joints) and a posture task on all joints
function hq_robot(rng,n)
    nj = n-6; nl = div(nj,5); limb(k) = 6+k*nl+1:6+(k+1)*nl; torso = 6+4*nl+1:n
    sz = [12, 3, 12, div(nj,2), nj]; m0 = 4
    A = zeros(m0+sum(sz),n); bu = zeros(n+size(A,1)); bl = zeros(n+size(A,1))
    bu[1:6] .= 1e30; bl[1:6] .= -1e30; bu[7:n] .= 1; bl[7:n] .= -1
    for i in 1:m0 # (mostly inactive)
        A[i,limb(i%4)] = randn(rng,nl); A[i,limb((i+1)%4)] = -randn(rng,nl)
        bu[n+i] = sqrt(2nl); bl[n+i] = -1e30
    end
    bps = Cint.(n+m0 .+ cumsum([0; sz])); r(i) = i-n
    for i in bps[1]+1:bps[2] # Contacts (consistent)
        A[r(i),1:6] = randn(rng,6); A[r(i),limb(div(i-bps[1]-1,6))] = randn(rng,nl)
    end
    for i in bps[2]+1:bps[3] # CoM
        A[r(i),:] = 0.3*randn(rng,n); A[r(i),1:6] = randn(rng,6)
        bu[i] = bl[i] = 0.3*randn(rng)
    end
    for i in bps[3]+1:bps[4] # Hands (often beyond the velocity bounds)
        A[r(i),1:6] = randn(rng,6); A[r(i),torso] = randn(rng,length(torso))
        A[r(i),limb(2+div(i-bps[3]-1,6))] = randn(rng,nl)
        bu[i] = bl[i] = 0.8*sqrt(nl)*randn(rng)
    end
    for i in bps[4]+1:bps[5] # Joint-limit avoidance (20% have to move away)
        A[r(i),6+rand(rng,1:nj)] = rand(rng,[-1,1])
        bu[i] = rand(rng) < 0.2 ? -0.1-0.3*rand(rng) : 0.2+rand(rng); bl[i] = -1e30
    end
    for i in bps[5]+1:bps[6] # Posture
        A[r(i),6+i-bps[5]] = 1; bu[i] = bl[i] = 0.3*randn(rng)
    end
    return Matrix{Float64}(I,n,n),A,bu,bl,bps
end

@testset "Hierarchical QP (robot-like hierarchy)" begin
    rng = MersenneTwister(7)
    nchecked, N = 0, 6
    for k in 1:N
        n = 26+2k # (>= 24 unknowns, for the blocked reflections)
        H,A,bu,bl,bps = hq_robot(rng,n)
        d = DAQPBase.Model()
        DAQPBase.setup(d,H,zeros(n),A,bu,bl,zeros(Cint,length(bu));break_points=bps)
        x,_,ef,_ = DAQPBase.solve(d); x = copy(x)
        @test ef == 1 || ef == 2
        xr = hq_reference(H,A,bu,bl,bps)
        isnothing(xr) && continue
        nchecked += 1
        c, cr = hq_level_costs(x,H,A,bu,bl,bps), hq_level_costs(xr,H,A,bu,bl,bps)
        @test c[1] < 1e-10
        for l in eachindex(c)
            c[l] < cr[l]-1e-2*cr[l]-1e-8 && break
            @test c[l] <= cr[l]+1e-2*cr[l]+1e-8
        end
    end
    @test nchecked >= N-1
end
