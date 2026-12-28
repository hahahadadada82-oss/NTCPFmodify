function output_file=r4u_prepare_neuronal_images(image_dir,output_file)
%R4U_PREPARE_NEURONAL_IMAGES Optional preparation from Kaggle original images.
% A new documented grayscale tensor, NOT a claim to recover an identical
% historical MAT. Select a single folder containing only the 283 raw images.
% Avoid full-array loading: write one 1200x1600 double slice at a time.
image_dir=char(java.io.File(char(image_dir)).getCanonicalPath());
output_file=char(output_file);
assert(isfolder(image_dir),'Select the folder containing the original neuronal images.');
assert(~isfile(output_file)&&~isfolder(output_file), ...
    'Prepared output already exists; select it instead of overwriting.');
assert(~isempty(regexp(output_file,'\.mat$','once')),'Use a MAT output path.');
items=dir(image_dir); items=items(~[items.isdir]);
allowed={'.png','.jpg','.jpeg','.tif','.tiff','.bmp'};
keep=false(size(items));
for k=1:numel(items)
    [~,~,ext]=fileparts(items(k).name); keep(k)=ismember(lower(ext),allowed);
end
items=items(keep);
assert(numel(items)==283, ...
    'Expected exactly 283 original images in the selected folder; found %d. Do not select masks or a dataset parent folder.',numel(items));
[~,order]=sort({items.name}); items=items(order);
names={items.name};
expected=[1200 1600 283];
parent=fileparts(output_file); if isempty(parent), parent=pwd; end
if ~isfolder(parent), mkdir(parent); end
tmp=[tempname(parent),'.mat'];
cleanup=onCleanup(@()remove_temp(tmp)); %#ok<NASGU>
metadata=struct('schema','r4u_real_prepared_v1','dataset_name','neuronal', ...
    'dims',expected,'source_path',image_dir,'source_variable','original images', ...
    'source_sha256','','preprocessing', ...
    ['NEW Kaggle-image construction: filename-sorted original images; MATLAB rgb2gray for RGB; ', ...
     'dense double grayscale in native pixel scale, no rescaling, cropping, resizing, masks or Tucker compression.'], ...
    'objective_space','Direct 1200x1600x283 grayscale neuronal tensor', ...
    'image_names',{names},'is_historical_tensor_replication',false);
save(tmp,'metadata','-v7.3');
mm=matfile(tmp,'Writable',true);
mm.Y(expected(1),expected(2),expected(3))=0;
digests=cell(1,283); pixel_classes=cell(1,283);
for k=1:283
    filename=fullfile(image_dir,items(k).name);
    [A,map]=imread(filename);
    assert(isempty(map),'Indexed image %s requires an explicit, documented intensity conversion.',items(k).name);
    if ndims(A)==3
        assert(size(A,3)==3,'Unexpected channel count: %s.',items(k).name);
        A=rgb2gray(A);
    end
    assert(isequal(size(A),expected(1:2)), ...
        'Unexpected dimensions %s for %s; original 1200x1600 required.',mat2str(size(A)),items(k).name);
    pixel_classes{k}=class(A);
    A=double(A);
    assert(all(isfinite(A(:)))&&all(A(:)>=0),'Invalid image intensities: %s.',items(k).name);
    mm.Y(:,:,k)=A;
    digests{k}=rr2_file_sha256(filename);
    if mod(k,25)==0||k==283, fprintf('Neuronal image slices %d/283\n',k); end
end
assert(numel(unique(pixel_classes))==1,'Mixed native pixel classes: require an explicit common scale.');
metadata.image_sha256=digests; metadata.pixel_class=pixel_classes{1};
lines=cellfun(@(a,b)[a '=' b],names,digests,'UniformOutput',false);
digest=java.security.MessageDigest.getInstance('SHA-256');
bytes=unicode2native(strjoin(lines,sprintf('\n')),'UTF-8');
digest.update(typecast(uint8(bytes(:)),'int8'));
raw=typecast(digest.digest(),'uint8');
metadata.source_sha256=lower(reshape(dec2hex(raw,2).',1,[]));
clear mm A
save(tmp,'metadata','-append');
assert(~isfile(output_file),'Output appeared during preparation; refusing to overwrite.');
[ok,msg]=movefile(tmp,output_file);
assert(ok,'Could not publish prepared neuronal tensor: %s',msg);
fprintf('Saved actual uncompressed neuronal Y: %s\n',output_file);
end
function remove_temp(file)
if isfile(file), delete(file); end
end
