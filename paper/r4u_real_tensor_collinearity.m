function report = r4u_real_tensor_collinearity(prepared_file,outdir,opts)
%R4U_REAL_TENSOR_COLLINEARITY  Memory-bounded pre-factorization diagnostics.
%   report = r4u_real_tensor_collinearity(prepared_file,outdir,opts)
% Input: v7.3 MAT containing numeric, real, finite, nonnegative 3-D tensor Y.
% opts.variable      = 'Y'  (optional alternate numeric MAT variable)
% opts.seed          = 1
% opts.fiber_samples = 1000 (unique uniform fiber IDs per mode)
% opts.pair_samples  = 50000 (distinct nonzero fiber pairs, draws with replacement)
% opts.max_rank      = 25   (maximum plotted sample singular-value index)
% opts.ranks         = opts.max_rank (requested indices for condition/energy)
% opts.block_slices  = 4    (maximum number of full frontal slices read at once)
% A single sequential pass extracts all sampled fibers and counts exact zero
% fibers. The SVD is of the sampled RAW fiber matrix, including zero columns,
% up to a common scalar applied for numerical scaling. It is NOT the SVD of
% the whole unfolding. Fiber cosine similarities are NOT CP-factor collinearity.
if nargin<3 || isempty(opts), opts=struct; end
assert(isstruct(opts)&&isscalar(opts),'opts must be a scalar struct.');
defaults=struct('variable','Y','seed',1,'fiber_samples',1000, ...
    'pair_samples',50000,'max_rank',25,'ranks',[],'block_slices',4);
names=fieldnames(opts);
assert(all(ismember(names,fieldnames(defaults))),'Unknown diagnostic option.');
for f=fieldnames(defaults).'
    if ~isfield(opts,f{1}), opts.(f{1})=defaults.(f{1}); end
end
if isempty(opts.ranks), opts.ranks=opts.max_rank; end
validateattributes(opts.seed,{'numeric'},{'scalar','real','finite','integer','nonnegative','<=',2^32-1});
validateattributes(opts.fiber_samples,{'numeric'},{'scalar','real','finite','integer','>=',2});
validateattributes(opts.pair_samples,{'numeric'},{'scalar','real','finite','integer','positive'});
validateattributes(opts.max_rank,{'numeric'},{'scalar','real','finite','integer','positive'});
validateattributes(opts.ranks,{'numeric'},{'vector','real','finite','integer','positive'});
validateattributes(opts.block_slices,{'numeric'},{'scalar','real','finite','integer','positive'});
prepared_file=char(string(prepared_file)); outdir=char(string(outdir));
opts.variable=char(string(opts.variable));
assert(isfile(prepared_file),'Cannot find prepared tensor: %s',prepared_file);
assert(H5F.is_hdf5(prepared_file), ...
    ['Input must be a real v7.3 MAT with a numeric 3-D variable, not a Git LFS ' ...
     'pointer. Use the prepared data from run_real_experiments.']);
w=whos('-file',prepared_file,opts.variable);
assert(numel(w)==1 && numel(w.size)==3 && all(w.size>0), ...
    'Variable %s must be a numeric 3-D tensor in %s.',opts.variable,prepared_file);
assert(ismember(w.class,{'double','single','uint8','uint16','uint32','uint64', ...
    'int8','int16','int32','int64','logical'}),'Input must be numeric/logical.');
dim=double(w.size);
pops=prod(dim)./dim;
sample_counts=min(pops,double(opts.fiber_samples));
rs=RandStream('mt19937ar','Seed',double(opts.seed));
ids=cell(1,3); F=cell(1,3);
for n=1:3
    ids{n}=randperm(rs,pops(n),sample_counts(n));
    F{n}=zeros(dim(n),sample_counts(n));
end
% Mode-1 fiber id -> (i2,i3); mode-2 id -> (i1,i3).
[j1,k1]=ind2sub(dim(2:3),ids{1});
[j2,k2]=ind2sub(dim([1,3]),ids{2});
% Mode-3 fiber id -> linear pixel index in every frontal slice.
m=matfile(prepared_file,'Writable',false);
zero_counts=zeros(1,3); mode3_nonzero=false(dim(1),dim(2));
fprintf('Scanning %s (%s), one pass, up to %d frontal slices per read.\n', ...
    prepared_file,mat2str(dim),opts.block_slices);
t=tic;
for lo=1:double(opts.block_slices):dim(3)
    hi=min(dim(3),lo+double(opts.block_slices)-1);
    block=double(subsref(m,substruct('.',opts.variable,'()', ...
        {':',':',lo:hi})));
    assert(isreal(block) && all(isfinite(block),'all') && all(block>=0,'all'), ...
        'Data contain negative, nonfinite, or complex entries (slices %d:%d).',lo,hi);
    for k=lo:hi
        page=block(:,:,k-lo+1);
        a=find(k1==k); b=find(k2==k);
        if ~isempty(a), F{1}(:,a)=page(:,j1(a)); end
        if ~isempty(b), F{2}(:,b)=page(j2(b),:).'; end
        F{3}(k,:)=reshape(page(ids{3}),1,[]);
        zero_counts(1)=zero_counts(1)+sum(~any(page,1));
        zero_counts(2)=zero_counts(2)+sum(~any(page,2));
        mode3_nonzero=mode3_nonzero | (page~=0);
    end
    if lo==1 || hi==dim(3) || mod(ceil(hi/double(opts.block_slices)),20)==0
        fprintf('  %d/%d slices scanned (%.1f s)\n',hi,dim(3),toc(t));
    end
end
clear block page
zero_counts(3)=sum(~mode3_nonzero,'all');
clear mode3_nonzero m

% Compact summaries and exact saved sample IDs permit reproduction.
[~,dataset_tag]=fileparts(prepared_file);
summary=table(repmat(string(dataset_tag),3,1),(1:3).',dim(:), ...
    pops(:),sample_counts(:),zero_counts(:),zero_counts(:)./pops(:), ...
    'VariableNames',{'dataset','mode','fiber_length','total_fibers', ...
    'sampled_fibers','zero_fibers_exact','zero_fiber_fraction_exact'});
fields={'sampled_nonzero_fibers','sampled_zero_fraction','cosine_pair_count', ...
    'cosine_mean','cosine_median','cosine_p90','cosine_max', ...
    'cosine_fraction_ge_08','cosine_fraction_ge_09','cosine_fraction_ge_095', ...
    'sample_sigma1_energy_fraction','sample_numerical_rank','sample_energy_effective_rank'};
for c=fields, summary.(c{1})=nan(3,1); end
pair_cosines=cell(1,3); sample_normalized_singular_values=cell(1,3);
rank_metrics=table();
for n=1:3
    A=F{n}; F{n}=[];
    cm=max(A,[],1); scale=max(cm);
    % Positive common scale does not change singular-value ratios/energy.
    % IMPORTANT: compute the spectrum BEFORE unit-normalizing individual fibers.
    if scale>0
        s=svd(A/scale,'econ');
    else
        s=zeros(min(size(A)),1);
    end
    if isempty(s)||s(1)==0
        sn=zeros(size(s)); numerical_rank=0;
        energy=nan(size(s));
        effective_rank=NaN;
    else
        sn=s/s(1);
        numerical_rank=sum(s>max(size(A))*eps(s(1)));
        energy=sn.^2/sum(sn.^2);
        effective_rank=1/sum(energy.^2);
    end
    sample_normalized_singular_values{n}=sn;
    summary.sample_numerical_rank(n)=numerical_rank;
    summary.sample_sigma1_energy_fraction(n)=energy(1);
    summary.sample_energy_effective_rank(n)=effective_rank;
    rr=unique(double(opts.ranks(:)),'stable');
    cr=nan(size(rr)); er=nan(size(rr)); sr=nan(size(rr));
    for j=1:numel(rr)
        if rr(j)<=numel(sn)
            sr(j)=sn(rr(j));
            er(j)=sum(energy(1:rr(j)));
            if numerical_rank==0
                cr(j)=NaN;
            elseif rr(j)>numerical_rank
                cr(j)=Inf; % numerically rank-deficient at requested rank
            else
                cr(j)=1/sn(rr(j));
            end
        end
    end
    q=table(repmat(string(dataset_tag),numel(rr),1),repmat(n,numel(rr),1), ...
        rr,sr,cr,er,'VariableNames',{'dataset','mode','requested_rank', ...
        'sample_sigmaR_over_sigma1','sample_sigma1_over_sigmaR','sample_topR_energy_fraction'});
    if n==1, rank_metrics=q; else, rank_metrics=[rank_metrics;q]; end %#ok<AGROW>

    % Remove zero fibers only for cosine statistics, never for the sample SVD.
    % Normalize via column maxima first to avoid small-norm underflow.
    valid=cm>0; A=A(:,valid);
    nv=size(A,2);
    summary.sampled_nonzero_fibers(n)=nv;
    summary.sampled_zero_fraction(n)=1-nv/sample_counts(n);
    if nv>=2
        A=A./cm(valid);
        A=A./vecnorm(A,2,1);
        np=double(opts.pair_samples);
        % Distinct indices within each pair; uniform ordered draws with replacement.
        i=randi(rs,nv,[np,1]); j=randi(rs,nv-1,[np,1]);
        j=j+(j>=i);
        values=zeros(np,1);
        for k=1:1024:np
            sel=k:min(np,k+1023);
            values(sel)=sum(A(:,i(sel)).*A(:,j(sel)),1).';
        end
        values=max(0,min(1,values));
        pair_cosines{n}=values;
        summary.cosine_pair_count(n)=numel(values);
        summary.cosine_mean(n)=mean(values);
        summary.cosine_median(n)=median(values);
        summary.cosine_p90(n)=linear_percentile(values,90);
        summary.cosine_max(n)=max(values);
        summary.cosine_fraction_ge_08(n)=mean(values>=.8);
        summary.cosine_fraction_ge_09(n)=mean(values>=.9);
        summary.cosine_fraction_ge_095(n)=mean(values>=.95);
    else
        pair_cosines{n}=zeros(0,1);
        summary.cosine_pair_count(n)=0;
    end
    fprintf('  Mode %d: %d sampled fibers, %d nonzero; median cosine %.5f; exact zero fraction %.5f.\n', ...
        n,sample_counts(n),nv,summary.cosine_median(n),summary.zero_fiber_fraction_exact(n));
end
report=struct('prepared_file',prepared_file,'variable',opts.variable, ...
    'dataset_tag',dataset_tag,'dimensions',dim,'options',opts, ...
    'summary',summary,'rank_metrics',rank_metrics,'sample_ids',{ids}, ...
    'sample_pair_cosines',{pair_cosines}, ...
    'sample_normalized_singular_values',{sample_normalized_singular_values}, ...
    'definition',['Uniform sampled raw tensor fibers; sampled nonzero pair cosines, ' ...
        'exact zero counts and SVD of sampled raw columns, not a CP-factor estimate.']);
if ~isfolder(outdir), mkdir(outdir); end
writetable(summary,fullfile(outdir,'fiber_collinearity_summary.csv'));
writetable(rank_metrics,fullfile(outdir,'sampled_unfolding_rank_metrics.csv'));
save(fullfile(outdir,'tensor_collinearity_report.mat'),'report','-v7.3');
make_figure(report,outdir);
disp(summary);
disp(rank_metrics);
fprintf('Tensor diagnostics saved to %s (no CP solver called).\n',outdir);
end

function q=linear_percentile(values,p)
x=sort(values); h=1+(numel(x)-1)*p/100;
a=floor(h); b=ceil(h); q=x(a)+(h-a)*(x(b)-x(a));
end

function make_figure(report,outdir)
f=figure('Visible','off','Color','w','Position',[100 100 1080 420]);
clean=onCleanup(@()close(f)); %#ok<NASGU>
tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
col=lines(3);
ax1=nexttile(tl); hold(ax1,'on');
has=false;
for n=1:3
    v=sort(report.sample_pair_cosines{n}); np=numel(v);
    if np>0
        % Display-thin only the plot (statistics and all samples saved).
        i=unique(round(linspace(1,np,min(np,3000)))).';
        stairs(ax1,[0;v(i);1],[0;i/np;1],'LineWidth',1.65, ...
            'Color',col(n,:),'DisplayName',sprintf('Mode %d',n));
        has=true;
    end
end
grid(ax1,'on'); box(ax1,'on'); xlim(ax1,[0 1]); ylim(ax1,[0 1]);
xlabel(ax1,'Cosine of two nonzero fibers'); ylabel(ax1,'Empirical CDF');
title(ax1,'Sampled fiber similarity');
if has, legend(ax1,'show','Location','northwest'); end
ax2=nexttile(tl); hold(ax2,'on'); has=false;
for n=1:3
    sn=report.sample_normalized_singular_values{n};
    r=1:min(numel(sn),max(report.options.max_rank,max(report.options.ranks)));
    positive=sn(r)>0;
    if any(positive)
        semilogy(ax2,r(positive),sn(r(positive)),'-o','MarkerSize',3, ...
            'LineWidth',1.55,'Color',col(n,:),'DisplayName',sprintf('Mode %d',n));
        has=true;
    end
end
set(ax2,'YScale','log'); grid(ax2,'on'); box(ax2,'on');
xlabel(ax2,'Sample singular-value index j'); ylabel(ax2,'Sampled \sigma_j / \sigma_1');
title(ax2,'Sampled raw unfolding spectrum');
if has, legend(ax2,'show','Location','best'); end
title(tl,strrep(report.dataset_tag,'_',' '),'Interpreter','none');
set([ax1 ax2],'FontSize',11);
exportgraphics(f,fullfile(outdir,'tensor_collinearity.pdf'),'ContentType','vector');
end
