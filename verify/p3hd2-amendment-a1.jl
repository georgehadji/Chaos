# Evidence of Amendment A1 of study p3-higher-dimensions-2: candidate decision rules on starts disjoint from the panel (own seeds; own MGS loop).
# julia --project=. -t 14 verify/p3hd2-amendment-a1.jl h1 | h2 | h3 <pilot store folder>
using HDF5, Chaoslab, StaticArrays, Statistics, LinearAlgebra, StableRNGs, SHA
const LY=Chaoslab.Lyapunov; const N1=2^20
gi(s)=isdefined(Chaoslab,s) ? getfield(Chaoslab,s) : getfield(Chaoslab.Integrators,s)
seedof(s)=reinterpret(UInt64,sha256("p3-higher-dimensions-2/a1-test/"*s)[1:8])[1]
rngof(s)=StableRNG(seedof(s))
const GR=EX_grid=Chaoslab.Experiments.record_grid(N1,1;points_per_decade=20,first_steps=100,extra_fractions=[])
isflow(c)=startswith(c,"f3")
fmap(s,k)=Chaoslab.IntegratorMap(s==:KahanLi ? gi(s)(8) : gi(s)(),HenonHeilesFlow(),1/k)
function sysof(c); c=="y3-a"&&return FroeschleMap(.5,.1,1e-3); c=="y3-b"&&return FroeschleMap(2.0,.5,.1); isflow(c)&&return fmap(:KahanLi,20)
  n=parse(Int,split(c,"-")[2][2:end]); endswith(c,"w") ? StandardMapChain(n,.5,.1;boundary=:open) : StandardMapChain(n,3.0,.2;boundary=:open) end
dimof(c)=startswith(c,"y4") ? 2parse(Int,split(c,"-")[2][2:end]) : 4
function starts(c,m); r=rngof(c); d=dimof(c)
  isflow(c)||return [SVector{d}(2pi*rand(r,d)) for _ in 1:m]
  E=c=="f3-e8" ? 1/8 : 1/12
  [random_energy_start(HenonHeilesFlow(),E,(-.5,1.),(-.5,.5),r)[1] for _ in 1:m] end
function mgs(W::SMatrix{d,k}) where {d,k}
  M=MMatrix{d,k}(W); r=MVector{k,Float64}(undef)
  @inbounds for j in 1:k; for i in 1:j-1; s=0.0; for a in 1:d; s+=M[a,i]*M[a,j]; end; for a in 1:d; M[a,j]-=s*M[a,i]; end; end
    n=0.0; for a in 1:d; n+=M[a,j]^2; end; n=sqrt(n); r[j]=n; for a in 1:d; M[a,j]/=n; end; end
  SMatrix{d,k}(M),SVector{k}(r) end
"finite-time spectrum at the grid gr, per step for maps and per time unit for flows"
function spec(sys,x0,Q0::SMatrix{d,k},gr,flow,dt) where {d,k}
  x=x0;Q=Q0;s=zero(SVector{k,Float64});out=Matrix{Float64}(undef,length(gr),k);g=1
  for n in 1:gr[end]; W=Chaoslab.tangent(sys,x)*Q; x=Chaoslab.forward(sys,x); flow||(x=mod.(x,2pi)); Q,r=mgs(W); s+=log.(r); if n==gr[g]; out[g,:]=s/(n*dt); g+=1; end; end
  out end
Q0(i,d,k)=LY.initial_deviations(20261012,i,Val(d),Val(k),Float64)
par(f,m)=(o=Vector{Any}(undef,m); Threads.@threads(:dynamic,for i in 1:m; o[i]=f(i); end); o)
rd(x)=round(x;sigdigits=3)
const L90=Dict("y3-a"=>.00953,"y3-b"=>.37529,"y4-n2-w"=>.1098,"y4-n3-w"=>.12226,"y4-n4-w"=>.13775,"y4-n5-w"=>.14948,"y4-n10-w"=>.17605,"y4-n2-s"=>.75089,"y4-n3-s"=>.79992,"y4-n5-s"=>.83978,"f3-e8"=>.05997,"f3-e12"=>.02048)
"screening of the prereg (1e5 steps): R, T, C or - and lambda_1"
function screen(c,X); f=isflow(c); dt=f ? 1/20 : 1.; s=sysof(c); d=dimof(c); par(i->begin l=spec(s,X[i],Q0(10^6+i,d,1),[10^4,10^5],f,dt)[:,1]; r=10l[2]/l[1]; t=1e5*dt; phi=max(1e-4,3log(t)/t)
  (r<=3&&l[2]<phi ? "R" : r>=5&&l[2]>=phi ? (r>=50||l[2]<=.25L90[c] ? "T" : "C") : "-",l[2]) end,length(X)) end
if ARGS[1] == "h1"
# agreement time n_agr against convergence time n_conv, and R(1e4), W and S from the screening
res=Any[]
for (c,ns,m) in ((("y3-a",3000,24),("y3-b",4000,20),("y4-n2-w",700,24),("y4-n3-w",1500,20),("y4-n10-w",0,2),("y4-n3-s",0,12),("f3-e8",2500,30)))
  f=isflow(c); dt=f ? 1/20 : 1.; s=sysof(c); d=dimof(c); X=starts(c,max(ns,m)); el=@elapsed begin
  J= ns==0 ? collect(1:m) : (z=first.(screen(c,X)); vcat(first(findall(==("T"),z),m),first(findall(==("C"),z),m)))
  o=par(a->(i=J[(a-1)÷3+1]; spec(s,X[i],Q0(1000*((a-1)%3+1)+i,d,d),GR,f,dt)),3length(J)) end
  g(n)=findfirst(==(n),GR); cnt=Dict{String,Int}()
  for a in eachindex(J); y=o[3a-2:3a]; l=y[1][:,1]; p=argmin(abs.(GR.-N1/10)); r=N1*l[end]/(GR[p]*l[p]); t=N1*dt; ref=l[end]
    lab=(r>=5&&ref>=max(1e-4,3log(t)/t)) ? (l[g(10^5)]/ref<=.2 ? "W1" : ref<=.25L90[c] ? "W2" : "S") : "x"; cnt[lab]=get(cnt,lab,0)+1; lab=="x"&&continue
    spread(h)=maximum(maximum(q[h,j] for q in y)-minimum(q[h,j] for q in y) for j in 1:d)
    q=findlast(h->spread(h)>.05ref,eachindex(GR)); na=q===nothing ? 1 : GR[min(q+1,end)]
    tol=[.05max(abs(y[1][end,j]),.1ref) for j in 1:d]; q=findlast(h->any(abs(k[h,j]-y[1][end,j])>tol[j] for k in y,j in 1:d),eachindex(GR)); nc=q===nothing ? 1 : GR[min(q+1,end)]
    push!(res,(c,lab,na,nc,spread(g(10^4))/ref,ref)) end
  println(c," ",rd(el)," s ",cnt); flush(stdout) end
sh(v)="n=$(length(v)) n_agr med $(median(x[3] for x in v)) [$(minimum(x[3] for x in v)), $(maximum(x[3] for x in v))] at N1 $(count(x->x[3]>=N1,v)) | n_conv med $(median(x[4] for x in v)) | R(1e4) med $(rd(median(x[5] for x in v))) | lambda med $(rd(median(x[6] for x in v)))"
for c in unique(first.(res)), l in ("S","W1","W2"); v=[x for x in res if x[1]==c&&x[2]==l]; isempty(v)||println(c," ",l," ",sh(v)) end
for F in ("y3","y4","f3"); S=[x for x in res if startswith(x[1],F)&&x[2]=="S"]; W=[x for x in res if startswith(x[1],F)&&x[2]!="S"]; isempty(W)&&continue
  println("FAMILY $F  Q_agr ",rd(median(x[3] for x in W)/median(x[3] for x in S)),"  Q_conv ",rd(median(x[4] for x in W)/median(x[4] for x in S)),"  M_W ",rd(median(x[5] for x in W)),"  M_W/M_S ",rd(median(x[5] for x in W)/median(x[5] for x in S))) end
end
if ARGS[1] == "h2"
X=vcat(starts("f3-e8",150),starts("f3-e12",1)); z=first.(screen("f3-e8",X)); C=first(findall(==("C"),z),44); println("F3 chaotic starts ",length(C))
for T in (10^4,5*10^4)
  run(s,k)=[y[1] for y in par(a->spec(fmap(s,k),X[C[a]],Q0(C[a],4,1),[T*k],true,1/k),length(C))]
  r=run(:KahanLi,40); for (s,k) in ((:KahanLi,10),(:Leapfrog,10),(:PEFRL,10)); y=run(s,k); println("H2b T=$T $s 1/$k d ",rd(mean(y)-mean(r)),"  se ",rd(std(y-r)/sqrt(length(C)))); flush(stdout) end
end
F=HenonHeilesFlow(); m=80
for T in (50,100,125,200); b=Dict((s,k,q)=>par(i->(M=fmap(s,k); maximum(abs.(spec(M,X[i],Q0(i,4,4),[T*k],true,1/k)[1,:]-LY._cqr_run(ContinuousQR(M,F;order=q,orthogonality_tol=10.0),X[i],Q0(i,4,4),T*k,i,:cpu,nothing,1)[3].lambda))),m) for (s,k,q) in ((:KahanLi,10,2),(:KahanLi,20,2),(:KahanLi,40,2),(:KahanLi,10,4),(:KahanLi,20,4),(:KahanLi,40,4),(:PEFRL,20,4)))
  sl(q,I)=(Y=[log2(median(b[:KahanLi,k,q][I])) for k in (10,20,40)]; (Y[1]-Y[3])/2); bs(q)=(rn=rngof("bs$q$T"); v=sort([sl(q,rand(rn,1:m,m)) for _ in 1:2000]); (v[5],v[1996]))
  println("H2c T=$T slope q=2 ",rd(sl(2,1:m))," ",rd.(bs(2)),"  q=4 ",rd(sl(4,1:m))," ",rd.(bs(4)),"  rho_int ",rd(median(b[:PEFRL,20,4])/median(b[:KahanLi,20,4]))) end
end
if ARGS[1] == "h3"
d=ARGS[2]; fs=sort(readdir(d;join=true))
rows=NamedTuple[]
for f in fs; h5open(f) do h
  ck=read(attributes(h)["chunk_key"]); kv=Dict(split(x,"=";limit=2) for x in split(ck," ") if occursin("=",x))
  g=h["orbits"]
  for id in keys(g); o=g[id]
    t=haskey(o,"t") ? read(o["t"]) : Int[]
    ser=Dict{String,Any}()
    for top in ("lyap","indicators","estimators","clv"); haskey(o,top)||continue
      for k in keys(o[top]); x=o[top][k]
        if x isa HDF5.Dataset; ser[k]=read(x) else for q in keys(x); y=x[q]; y isa HDF5.Dataset && (ser[k*"/"*q]=read(y)); end; end
      end
    end
    push!(rows,(;kv,id=parse(Int,id),ic=read(attributes(o)["ic"]),t,ser))
  end end end
# H3b with the detection time read on the recorded grid; pilot store, pseudo horizon 1e4
R=rows; D=Dict((r.kv["cell"][7:end],r.kv["method"],r.id)=>r for r in R if r.kv["precision"]=="Float64"&&r.kv["frame"]=="a"&&r.kv["integrator"] in ("-","KahanLi,8,1/20"))
T=D[first(keys(D))].t; for r in values(D); length(r.t)==141&&(global T=r.t); end
pr=[argmin(abs.(T.-t/10)) for t in T]; med(v)=median(v)
for F in ("y3","y4","y4w","y4s","f3"); td=Dict{String,Vector{Float64}}(); lat=Dict{String,Int}()
 for (c,m,i) in keys(D); m=="L5"||continue; startswith(c,F[1:2])||continue; (F=="y4w"&&!endswith(c,"w")||F=="y4s"&&!endswith(c,"s"))&&continue
  f=F=="f3"; dt=f ? .05 : 1.; l=D[(c,"L5",i)].ser["L5"][:,1]; t=1e4dt; (1e4l[end]/(1e3*l[pr[end]])>=5&&l[end]>=max(1e-4,3log(t)/t))||continue
  tg=f ? "tg_f" : "tg_m"; ga=f ? "ga4_f" : "ga4_m"; a=D[(c,tg,i)].ser; g=D[(c,ga,i)].ser; v=Dict{String,Vector{Bool}}()
  rat(x)=[x[h]/x[pr[h]]>=5 for h in eachindex(T)]; v["FLI"]=rat(a[tg*"/FLI.fli"]); v["MEGNO"]=rat(a[tg*"/MEGNO.Ybar20_1"]); f&&(v["OFLI"]=rat(a[tg*"/OFLI.ofli"]))
  for (k,p) in ((2,0),(3,2),(4,4)); x=g[ga*"/GALI.gali$k"]; v["GALI$k"]=[x[h]<=1e-3*float(T[h])^-p for h in eachindex(T)]; end
  for (k,x) in v; Nc=k=="GALI4" ? 1600 : 10^4; e=findlast(<=(Nc),T); h=findlast(!,x[1:e]); s=h===nothing ? 1 : h+1; val= s<=e ? max(T[s],50) : Nc; cap=Nc÷4; push!(get!(td,k,Float64[]),val<=cap ? val : cap); end end
 isempty(td)&&continue; println(F," n=",length(first(values(td)))," median (share at 50 / share at cap): ",join(["$k $(med(x)) ($(round(mean(x.<=50);digits=2))/$(round(mean(x.>=(k=="GALI4" ? 400 : 2500));digits=2)))" for (k,x) in sort(collect(td))],", "),"  Q ",round(maximum(med.(values(td)))/minimum(med(x) for (k,x) in td if med(x)<(k=="GALI4" ? 400 : 2500));digits=2)) end
end
