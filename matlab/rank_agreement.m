function rank_agreement(inputDir,outputCsv)
% Compute concordance and Kendall tau-b over nonempty regions.
names=["Manchester","CHI","Chile_Power","US_air","US_fiber","SiouxFalls"];
[x,y]=ndgrid(1:100,1:100); grid=[x(:),y(:)]/100;
out=[];
ij=nchoosek(1:12,2);
for net=names
    D=load(fullfile(inputDir,net+".mat"),'A','positions'); A=D.A;
    n=size(A,1); [C,metrics]=compute_expanded_centralities(A);
    V=virtualNodeDivide(A,D.positions,.01);
    [u,v]=ind2sub([n,n],V(:,3));deg=sum(A,2);edgeBenefit=C(u,:)./deg(u)+C(v,:)./deg(v);
    d1=pdist2(D.positions,grid);d2=pdist2(V(:,1:2),grid);
    for r=.005:.005:.02
       nm=d1<r;vm=d2<r;
       active=any(nm,1)|any(vm,1);nm=nm(:,active);vm=vm(:,active);
       benefit=full(nm.'*C+vm.'*edgeBenefit);
       for p=0:.2:2
          cost=nm.'*(C(:,1).^p)+vm.'*(V(:,4).^p);
          scores=benefit./cost;
          ranks=tiedrank(scores); z=ranks-mean(ranks,1);
          % With tied midranks, the summed individual dispersion incorporates the tie correction.
          conc=sum(sum(z,2).^2)/(12*sum(z.^2,'all'));
          ordered=sort(scores,1,'descend'); h=double(scores>=ordered(ceil(size(scores,1)*.1),:));
          shared=h.'*h; jacc=shared./(sum(h,1)+sum(h,1).'-shared);
          K=corr(scores,'Type','Kendall');
          tau=K(sub2ind([12 12],ij(:,1),ij(:,2)));
          out=[out;find(net==names),r,p,conc,mean(jacc(triu(true(12),1))),tau(:).'];
       end
    end
    clear d1 d2
end
assert(size(out,1)==264);
cols=["network","R","p","W","J",reshape(string(metrics(ij(:,1)))+"_"+string(metrics(ij(:,2))),1,[])];
T=array2table(out,'VariableNames',cols);
T.network=reshape(names(T.network),[],1);
writetable(T,outputCsv)
end
