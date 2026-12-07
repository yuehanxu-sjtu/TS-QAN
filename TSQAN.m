classdef TSQAN
methods(Static)
function r = rate(p)
    assert(p.keptModes>=1 && p.keptModes<=p.totalModes && mod(p.keptModes,1)==0);
    r=p.Rs*p.keptModes/p.totalModes;
end
function y = flat(A)
    y=reshape(A.',[],1);
end
function D = allocation(F,iso)
    persistent cachedF cachedIso cachedD
    if isequal(cachedF,F)&&isequal(cachedIso,iso), D=cachedD; return; end
    assert(iso>=0 && F>=1);
    if F==1, D=1; else
        K=triu(ones(F),1); K=K-K.'; K=K/max(sum(abs(K),2));
        D=expm(asin(sqrt(10^(-iso/10)))*K);
    end
    cachedF=F; cachedIso=iso; cachedD=D;
end
function [X,P] = cov(va,H,noise)
    va=va(:); noise=noise(:);
    A=diag(va+1); C=sqrt(va.*(va+2)).*H.';
    B=eye(size(H,1))+(H.*va.')*H.'+diag(noise);
    X=[A C;C.' B]; P=[A -C;-C.' B];
end
function nu = sym(X,P)
    C=chol((X+X.')/2,'lower'); A=C.'*P*C;
    vals=eig((A+A.')/2);
    assert(min(vals)>-1e-8,'Invalid symplectic spectrum');
    nu=sqrt(max(vals,0));
end
function S = entropy(X,P)
    nu=TSQAN.sym(X,P);
    assert(min(nu)>=1-1e-7,'Nonphysical covariance');
    a=(nu(nu>1+1e-10)-1)/2;
    S=sum((a+1).*log2(a+1)-a.*log2(a));
end
function G = cond(Q,M,p,sgn)
    k=size(Q,1)-M; I=eye(M); v=1+2*p.VEL/(1-p.ETA);
    s=sqrt(v*v-1); e=sqrt(p.ETA); l=sqrt(1-p.ETA);
    A=Q(1:k,1:k); C=Q(1:k,k+1:end); B=Q(k+1:end,k+1:end); Z=zeros(k,M);
    K=[A,-l*C,Z;-l*C.',(1-p.ETA)*B+p.ETA*v*I,e*s*sgn*I;Z.',e*s*sgn*I,v*I];
    R=[e*C;e*l*(v*I-B);l*s*sgn*I]; W=p.ETA*B+((1-p.ETA)*v+1)*I;
    G=K-R*(W\R.'); G=(G+G.')/2;
end
function h = chi(X,P,M,p)
    h=max(TSQAN.entropy(X,P)-TSQAN.entropy(TSQAN.cond(X,M,p,1),TSQAN.cond(P,M,p,-1)),0);
end
function s = logdet(A)
    C=chol((A+A.')/2); s=2*sum(log(diag(C)));
end
function v = mi(X,F,M,joint,p)
    if joint, a=1:F; b=size(X,1)-M+1:size(X,1); else, a=1; b=size(X,1); end
    A=X(a,a)+eye(numel(a)); C=sqrt(p.ETA)*X(a,b);
    B=p.ETA*X(b,b)+(2-p.ETA+2*p.VEL)*eye(numel(b));
    v=(TSQAN.logdet(B)-TSQAN.logdet(B-C.'*(A\C)))/log(2);
end
function gs = groups(q)
    [F,B]=size(q.ep); gs={};
    for f=1:F
        z=[q.ep(f,:).',q.be(f,:).',q.fe(f,:).'];
        seen=false(B,1);
        for j=1:B
            if seen(j), continue; end
            same=all(z==z(j,:),2); seen(same)=true;
            gs{end+1}=((f-1)*B+find(same)).';
        end
    end
end
function [x,y,diff] = reduce(X,P,F,gs)
    sz=[ones(1,F),cellfun(@numel,gs)]; rep=[1:F,F+cellfun(@(g)g(1),gs)];
    sc=sqrt(sz(:)); x=X(rep,rep).*(sc*sc.'); y=P(rep,rep).*(sc*sc.'); diff=zeros(0,2);
    for k=1:numel(gs)
        g=gs{k}; n=numel(g); i=F+k;
        if n>1
            d=X(rep(i),rep(i))-X(rep(i),F+g(2));
            x(i,i)=x(i,i)-(n-1)*d; y(i,i)=y(i,i)-(n-1)*d;
            diff(end+1,:)=[n-1,d];
        end
    end
    assert(min([TSQAN.sym(x,y);diff(:,2)])>=1-1e-7,'Nonphysical reduced covariance');
end
function [z,up,dn] = tailQuantiles(m,N,p)
    persistent m0 N0 e0 z0 up0 dn0
    e=p.NET_EPS/(5*N*4); df=m-1;
    assert(df>0 && e>0 && e<0.5);
    if isequal(m0,m)&&isequal(N0,N)&&isequal(e0,e)
        z=z0;up=up0;dn=dn0;return;
    end
    if df>=1e6 && e>=1e-100
        lt=@(x) -(df+1)/2.*log1p(x.^2/df);
        lc=@(x) TSQAN.chiStdLogDensity(x,df);
        z=TSQAN.tailRoot(lt,1,e);
        zl=TSQAN.tailRoot(lc,-1,e);
        zu=TSQAN.tailRoot(lc,1,e);
        up=1/(1-sqrt(2/df)*zl); dn=1/(1+sqrt(2/df)*zu);
    else
        b=betaincinv(2*e,df/2,.5); z=sqrt(df*(1-b)/b);
        up=df/(2*gammaincinv(e,df/2,'lower'));
        dn=df/(2*gammaincinv(e,df/2,'upper'));
    end
    assert(isfinite(z)&&z>0&&isfinite(up)&&up>1&&dn>0&&dn<1,'Invalid PE tail quantiles');
    m0=m; N0=N; e0=e; z0=z;up0=up;dn0=dn;
end
function y=chiStdLogDensity(x,df)
    a=df/2; u=x/sqrt(a); v=zeros(size(u));
    for k=18:-1:2, v=(-1)^(k+1)/k+u.*v; end
    y=a.*u.^2.*v-log1p(u);
end
function z=tailRoot(logf,sgn,e)
    Z=integral(@(x) exp(logf(x)),-40,40,'AbsTol',1e-12,'RelTol',1e-11);
    fun=@(q) TSQAN.logTail(logf,sgn,q,Z)-log(e);
    z=fzero(fun,[0 39],optimset('TolX',1e-11));
end
function y=logTail(logf,sgn,q,Z)
    l=logf(sgn*q);
    v=integral(@(x) exp(logf(sgn*x)-l),q,40,'AbsTol',1e-13,'RelTol',1e-11);
    y=l+log(v/Z);
end
function [lo,hi,sl,su] = bounds(t,s,v,m,N,p)
    [z,up,dn]=TSQAN.tailQuantiles(m,N,p);
    w=z*sqrt(s./(m*v)); lo=max(t-w,0); hi=min(t+w,sqrt(p.ETA/2)); sl=s*dn; su=s*up;
end
function d = df(n,N,a,p)
    e=p.NET_EPS/(5*N*a); d=7*sqrt(log2(1/e)/n)+2*log2(1/e)/n;
end
function d = mdr(n,pr,N,M,a,p)
    if n<=0||pr<=0, d=Inf; return; end
    m=n/p.GROUP; dim=p.GROUP*M/2; e=p.NET_EPS/(5*2*N*a); delta=pr*(e/2)^2/3;
    d=2*(4*(dim+1)*sqrt(1-2*log2(delta))/sqrt(m)+log2(m)*sqrt(2*log(2/e)/m)+(-2*log2(sqrt(2)*e/2)-log2(pr*(1-(e/2)^2/3))+log2(1/e))/m)/p.GROUP;
end
function rates = evaluateJoint(p,q,L,iso)
    [F,B]=size(q.ep); N=F*B; va=q.va(:); gs=TSQAN.groups(q);
    f=ceil((1:N).'/B); kp=TSQAN.rate(p);
    ep=TSQAN.flat(q.ep); beta=TSQAN.flat(q.be);
    rows=cell(8,8); k=0; sec={'AC','FS','CS','FC'};
    status={'asymptotic_model','sampled_PE_performance','conditional_proxy','conditional_proxy'};
    for rec={'local','global'}
        D=TSQAN.allocation(F,iso); if strcmp(rec{1},'local'), D=diag(diag(D)); end
        H=repelem(D,B,1)*sqrt(10^(-p.ALPHA*L/10)/B);
        main=H(sub2ind([N,F],(1:N).',f)).^2;
        cross=max((H.^2)*va-main.*va(f),0); intr=sum(H.^2,2).*ep;
        t=sqrt(p.ETA*main/2); s=1+p.VEL+p.ETA/2*(cross+intr);
        [lo,hi,sl,su]=TSQAN.bounds(t,s,va(f),2*p.PE*p.NS,N,p);
        [X,P]=TSQAN.cov(va,H,intr); jnom=TSQAN.jointInfo(X,P,F,gs,p);
        nu=min(TSQAN.sym(X,P)); assert(nu>=1-1e-8);
        je=[jnom(1),jnom(2)];
        vals=linspace(0,1,p.grid); coords={};
        for a=vals, for b=vals, coords(end+1,:)={a,b}; end, end
        if numel(gs)>F
            z=mod(f-1,2); coords=[coords;{z,1-z;1-z,z;z,z;1-z,1-z}];
        end
        for c=1:size(coords,1)
            tt=lo+(hi-lo).*coords{c,1}; ss=sl+(su-sl).*coords{c,2}; ratio=tt./t; hh=H.*ratio;
            if norm(hh,2)>1+1e-10, continue; end
            noise=(ss-1-p.VEL)*2/p.ETA-cross.*ratio.^2;
            if any(noise<0)
                if any(1+p.VEL+p.ETA/2*cross.*ratio.^2>su+1e-12), continue; end
                noise=max(noise,0);
            end
            [xx,pp]=TSQAN.cov(va,hh,noise); nu=min(nu,min(TSQAN.sym(xx,pp))); assert(nu>=1-1e-8);
            jj=TSQAN.jointInfo(xx,pp,F,gs,p);
            je=[min(je(1),jj(1)),max(je(2),jj(2))];
        end
        raw=mean(beta)*jnom(1)-jnom(2); wc=mean(beta)*je(1)-je(2); pr=1-p.FER;
        n=p.NS*(1-p.PE)*(1-p.HEAD)*pr;
        d=N*TSQAN.df((1-p.PE)*p.NS,1,1,p); dc=TSQAN.mdr(p.NS,1,1,N,1,p);
        fc=TSQAN.mdr(n,pr,1,N,1,p);
        v=[kp*max(raw,0),kp*n/p.NS*max(wc-d,0),kp*max(raw-dc,0),kp*n/p.NS*max(wc-fc,0)];
        for j=1:4
            k=k+1; rows(k,:)={[rec{1},'_all_measured'],sec{j},v(j),L,F,B,iso,status{j}};
        end
    end
    rates=cell2table(rows,'VariableNames',{'policy','security_mode','sum_skr_bps','L','F','B','iso','status'});
end
function j = jointInfo(X,P,F,gs,p)
    [x,y,diff]=TSQAN.reduce(X,P,F,gs);
    j=[TSQAN.mi(x,F,numel(gs),true,p),TSQAN.chi(x,y,numel(gs),p)];
    for i=1:size(diff,1), j(2)=j(2)+diff(i,1)*TSQAN.chi(diff(i,2),diff(i,2),1,p); end
end
function [q,users] = reconstruct(p,A)
    F=19; B=16; nMeasured=5; nCopied=11;
    assert(isequal(size(A),[95 4]) && all(isfinite(A(:))),'Expected 95 x 4 calibration matrix');
    z=cell(1,4);
    for k=1:4
        z{k}=reshape(A(:,k),nMeasured,F).';
    end
    assert(all(z{1}(:)>0)&&all(z{2}(:)>=0)&&all(z{3}(:)>0&z{3}(:)<=1)&&all(z{4}(:)>=0&z{4}(:)<1),'Invalid calibrated parameters');
    baseline=mean(z{1},2); D=TSQAN.allocation(F,30); H=D*sqrt(10^(-p.ALPHA*5/10)/B);
    scores=zeros(F,nMeasured);
    for f=1:F
        for h=1:nMeasured
            v=baseline; v(f)=z{1}(f,h); hh=H(f,:);
            [X,P]=TSQAN.cov(v,hh,sum(hh.^2)*z{2}(f,h)); pair=[f,F+1];
            scores(f,h)=max(z{3}(f,h)*TSQAN.mi(X(pair,pair),1,1,false,p)-TSQAN.chi(X,P,1,p),0);
        end
    end
    [~,j]=min(abs(scores-mean(scores,2)),[],2); idx=sub2ind([F nMeasured],(1:F).',j);
    full=cell(1,4); picked=cell(1,4);
    for k=1:4
        picked{k}=z{k}(idx); full{k}=[z{k},repmat(picked{k},1,nCopied)];
        assert(isequal(full{k}(:,1:nMeasured),z{k}));
        assert(isequal(full{k}(:,nMeasured+1:end),repmat(picked{k},1,nCopied)));
    end
    q.va=picked{1}; q.vaRecord=full{1}; q.ep=full{2}; q.be=full{3}; q.fe=full{4};
    ff=(1:F).'; f=repelem(ff,B); b=repmat((1:B).',F,1); h=b;
    copied=b>nMeasured; h(copied)=j(f(copied)); sourceId=(f-1)*nMeasured+h;
    users=table(f,b,(1:F*B).',sourceId,~copied,TSQAN.flat(full{1}),TSQAN.flat(full{2}),TSQAN.flat(full{3}),TSQAN.flat(full{4}),q.va(f), ...
        'VariableNames',{'frequency','branch','user_id','source_user_id','measured','VA','excess_noise','beta','FER','VA_joint_reference'});
    assert(height(users)==304 && sum(users.measured)==95 && sum(~users.measured)==209);
end
function [rates,userRates] = evaluateConditional(p,q,L,iso)
    assert(any(strcmp(p.trustedMethod,{'joint','pairwise'})),'Unknown trusted method');
    jointRates=TSQAN.evaluateJoint(p,q,L,iso);
    [F,B]=size(q.ep); N=F*B; assert(isfield(q,'vaRecord')&&isequal(size(q.vaRecord),[F B]));
    vaRecord=TSQAN.flat(q.vaRecord);ep=TSQAN.flat(q.ep);be=TSQAN.flat(q.be);fe=TSQAN.flat(q.fe);
    gs=TSQAN.groups(q); f=ceil((1:N).'/B); ur=cell(N*16,7); ir=0;
    for ff=1:F
        members=(ff-1)*B+(1:B); v=[vaRecord(members),ep(members),be(members),fe(members)];
        [~,ia,ic]=unique(v,'rows','stable');
        for a=1:numel(ia)
            k=members(ia(a)); ks=members(ic==a); va=q.va(:); va(ff)=vaRecord(k);
            gg=gs; g=find(cellfun(@(h) any(h==k),gg),1); other=gg{g}; other(other==k)=[];gg(g)=[];
            if ~isempty(other),gg{end+1}=other;end;gg{end+1}=k;
            reps=cellfun(@(h)h(1),gg).';sc=sqrt(cellfun(@numel,gg)).';
            for rec={'local','global'}
                D=TSQAN.allocation(F,iso);if strcmp(rec{1},'local'),D=diag(diag(D));end
                H=repelem(D,B,1)*sqrt(10^(-p.ALPHA*L/10)/B);
                main=H(sub2ind([N,F],(1:N).',f)).^2;cross=max((H.^2)*va-main.*va(f),0);intr=sum(H.^2,2).*ep;
                t=sqrt(p.ETA*main/2);s=1+p.VEL+p.ETA/2*(cross+intr);
                [lo,hi,sl,su]=TSQAN.bounds(t,s,va(f),2*p.PE*p.NS,N,p);
                nom=TSQAN.targetInfo(p,va,H,intr,k,ff,reps,sc);mn=nom(1);mx=nom(2:5);
                vals=linspace(0,1,p.grid);coords={};for x=vals,for y=vals,coords(end+1,:)={x,y};end,end
                if numel(gs)>F,z=mod(f-1,2);coords=[coords;{z,1-z;1-z,z;z,z;1-z,1-z}];end
                for c=1:size(coords,1)
                    tt=lo+(hi-lo).*coords{c,1};ss=sl+(su-sl).*coords{c,2};ratio=tt./t;hh=H.*ratio;
                    if norm(hh,2)>1+1e-10,continue;end
                    noise=(ss-1-p.VEL)*2/p.ETA-cross.*ratio.^2;
                    if any(noise<0)
                        if any(1+p.VEL+p.ETA/2*cross.*ratio.^2>su+1e-12),continue;end
                        noise=max(noise,0);
                    end
                    ii=TSQAN.targetInfo(p,va,hh,noise,k,ff,reps,sc);mn=min(mn,ii(1));mx=max(mx,ii(2:5));
                end
                mn=min(mn,log2(1+lo(k)^2*va(ff)/su(k)));
                cor=p.ETA*(H.*va.')*H(k,:).';rr=hi./t;di=2*(lo.^2.*va(f)+sl);r=(cor.*rr(k).*rr).^2./(di(k)*di);r(k)=0;
                upper=Inf;if all(r<1),upper=-sum(log2(1-r));end;mx(3)=max(mx(3),upper);
                w=max(2*(1+p.VEL)./rr.^2,2*sl./rr.^2-p.ETA*cross);
                [~,ju]=TSQAN.targetResidual(p,va,H,w,k);assert(ju+1e-9>=mx(4),'Joint upper bound violation');mx(4)=max(mx(4),ju);
                for pol={'untrusted','trusted'}
                    adv=1+strcmp(pol{1},'trusted');pr=1-fe(k);n=p.NS*(1-p.PE)*(1-p.HEAD)*pr;
                    d=TSQAN.df((1-p.PE)*p.NS,N,adv,p);dc=TSQAN.mdr(p.NS,1,N,1,adv,p);fc=TSQAN.mdr(n,pr,N,1,adv,p);
                    m=2; if strcmp(p.trustedMethod,'pairwise'), m=1; end
                    hn=nom(2); hw=mx(1);
                    if adv==2, hn=max(nom(3),nom(3+m)); hw=max(mx(2),mx(2+m)); end
                    raw=be(k)*nom(1)-hn; wc=be(k)*mn-hw;
                    v0=TSQAN.rate(p)*max([raw,wc-d,raw-dc,wc-fc],0).*[1,n/p.NS,1,n/p.NS];
                    sec={'AC','FS','CS','FC'}; name=[rec{1},'_',pol{1}];
                    for kk=ks(:).', for ss=1:4
                        ir=ir+1; ur(ir,:)={L,name,sec{ss},kk,ff,mod(kk-1,B)+1,v0(ss)};
                    end, end
                end
            end
        end
    end
    assert(ir==N*16);
    userRates=cell2table(ur,'VariableNames',{'L','policy','security_mode','user_id','frequency','branch','sum_skr_bps'});
    rows=cell(24,8); n=0; sec={'AC','FS','CS','FC'};
    status={'asymptotic_model','sampled_PE_performance','conditional_proxy','conditional_proxy'};
    for rec={'local','global'}
        for pol={'untrusted','trusted','all_measured'}
            name=[rec{1},'_',pol{1}];
            for j=1:4
                n=n+1;
                if strcmp(pol{1},'all_measured')
                    a=strcmp(jointRates.policy,name)&strcmp(jointRates.security_mode,sec{j}); assert(sum(a)==1);
                    v=jointRates.sum_skr_bps(a);
                else
                    a=strcmp(userRates.policy,name)&strcmp(userRates.security_mode,sec{j}); assert(sum(a)==N);
                    v=sum(userRates.sum_skr_bps(a));
                end
                state=status{j};
                if j==1 && ~strcmp(pol{1},'all_measured'), state='conditional_calibration_reconstruction'; end
                rows(n,:)={name,sec{j},v,L,F,B,iso,state};
            end
        end
    end
    rates=cell2table(rows,'VariableNames',{'policy','security_mode','sum_skr_bps','L','F','B','iso','status'});
end
function out=targetInfo(p,va,H,noise,k,f,reps,sc)
    F=numel(va);[X,P]=TSQAN.cov(va,H(k,:),noise(k));pair=[f,F+1];
    ii=TSQAN.mi(X(pair,pair),1,1,false,p);hu=TSQAN.chi(X,P,1,p);
    [xx,pp]=TSQAN.cov(va,H(reps,:).*sc,noise(reps));nu=min([TSQAN.sym(xx,pp);1+min(noise)]);assert(nu>=1-1e-7);
    ht=TSQAN.chi(xx,pp,1,p);[ub,j]=TSQAN.targetResidual(p,va,H,2+2*p.VEL+p.ETA*noise,k);out=[ii,hu,ht,ub,j];
end
function [ub,j]=targetResidual(p,va,H,w,k)
    U=H.*sqrt(p.ETA*va(:)).';di=w+sum(U.^2,2);c=U*U(k,:).';r=c.^2./(di(k)*di);r(k)=0;
    ub=-sum(log2(1-r));b=U(k,:).'/w(k);invd=1/w(k)-b.'*((eye(numel(va))+U.'*(U./w))\b);j=max(log2(di(k)*invd),0);
end
end
end
