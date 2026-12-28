function rr2_prepare_coil20(image_dir,output_file)
%RR2_PREPARE_COIL20 Prepare the archived COIL task from actual local PNGs.
% Retains maximum-pixel normalization from the existing classification script.
% No images are downloaded; missing/inconsistent source data are an error.
assert(~exist(output_file,'file'),'Output exists; use a new prepared-data filename.');
files=dir(fullfile(image_dir,'*.png'));
assert(numel(files)==1440,'Expected the processed COIL-20 set of 1440 PNGs.');
[~,order]=sort({files.name}); files=files(order);
Y=zeros(128,128,1440); labels=zeros(1440,1); names=cell(1440,1);
for i=1:numel(files)
    names{i}=files(i).name;
    token=regexp(names{i},'^obj(\d+)__?(\d+)\.png$','tokens','once');
    assert(~isempty(token),'Unexpected COIL filename: %s.',names{i});
    labels(i)=str2double(token{1});
    image_value=imread(fullfile(files(i).folder,files(i).name));
    if ndims(image_value)==3, image_value=rgb2gray(image_value); end
    assert(isequal(size(image_value),[128,128]),'Expected 128x128 processed images.');
    Y(:,:,i)=double(image_value);
end
assert(isequal(unique(labels),(1:20)'),'Expected object labels 1 through 20.');
assert(all(accumarray(labels,1,[20,1])==72),'Expected 72 images per object.');
maximum=max(Y(:)); assert(maximum>0,'Images have zero intensity.');
Y=Y/maximum;
metadata=struct('dataset_name','COIL20_processed', ...
    'preprocessing','Filename-sorted PNGs, grayscale, double, divide by global maximum pixel', ...
    'objective_space','128x128x1440 image tensor after maximum-pixel normalization', ...
    'source_directory',image_dir,'image_names',{names},'pixel_divisor',maximum, ...
    'feature_protocol','Transductive: all unlabeled images are factorized before splitting rows');
save(output_file,'Y','labels','metadata','-v7.3');
end
