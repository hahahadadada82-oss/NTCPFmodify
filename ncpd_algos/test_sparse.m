%% test for sparse synthetic data

n=4; %4 classes of problems
K=16;  %number of instances for every class
m=20;   %number of algorithms
P=20;   %number of repetation of every algorithm for each instance
tautimes=zeros([m,n*K]);
steps=zeros([m,n*K]);
results=zeros([m,n*K]);  
s={[120 120 100],[120 120 100],[120 120 100],[120 120 100]};
sparsity=[0.3,0.3,0.3,0.3];
R=[5,5,25,25];
l1=[0,1,0,1];                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                      
l2=l1;
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           
stepmethodset={'HA','HFA','HFB'};
modifyset={'N','R','E'};
projchooseset={'BF','AF'};


for j=1:n 
    for k=1:K
        %generate random tensors
        %Seed = (j-1)*K+k; 
        [X,~,~]=test_CreateTensor_sparse(s{j},R(j),sparsity(j),l1(j),l2(j));  
        X=double(X);
        step=cell([m,1]);tautime=cell([m,1]);result=cell([m,1]);
        for i=1:m
            step{i}=zeros([P,1]);tautime{i}=zeros([P,1]);result{i}=zeros([P,1]);
        end
        for p=1:P
            opt.U=randn(s{j}(1),R(j));
            opt.V=randn(s{j}(2),R(j));
            opt.W=randn(s{j}(3),R(j));
            [U,V,W,out] = herBCD(X,R(j),opt);
            step{1}(p)=length(out.f);
            tautime{1}(p)=out.t(end);
            result{1}(p)=out.f(end);
            opt.stepmethod='HC';
            [U,V,W,out]=HalpernBCD(X,R(j),opt);
            step{2}(p)=length(out.f);
            tautime{2}(p)=out.t(end);
            result{2}(p)=out.f(end);
            for typestep=1:3
                for typemodify=1:3
                   for typeproj=1:2
                        opt.projchoose=projchooseset{typeproj};
                        opt.modify=modifyset{typemodify};
                        opt.stepmethod=stepmethodset{typestep};
                        [U,V,W,out]=HalpernBCD(X,R(j),opt);
                        step{2+typeproj+(typemodify-1)*2+(typestep-1)*6}(p)=length(out.f);
                        tautime{2+typeproj+(typemodify-1)*2+(typestep-1)*6}(p)=out.t(end);
                        result{2+typeproj+(typemodify-1)*2+(typestep-1)*6}(p)=out.f(end);
                    end
                end    
            end
            
        end

        for i=1:m
            [results(i,(j-1)*K+k),idx]=min(result{i});
            steps(i,(j-1)*K+k)=step{i}(idx);
            tautimes(i,(j-1)*K+k)=tautime{i}(idx);
        end
    end
end
algorithm_name={'HER','HC'};
for typestep=1:3
    for typemodify=1:3
        for typeproj=1:2
            algorithm_name=[algorithm_name,sprintf('%s%s%s',stepmethodset{typestep},modifyset{typemodify},projchooseset{typeproj})];
        end 
    end    
end

plot_tau_color(steps, algorithm_name)
exportgraphics(gcf, 'sparse_steps_overall.eps', 'ContentType', 'vector', 'Colorspace', 'cmyk', 'Resolution', 300);



