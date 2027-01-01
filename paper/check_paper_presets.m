function check_paper_presets()
%CHECK_PAPER_PRESETS Exercise the read-only public planner without packages.
root=tempname();
opts=struct('results_root',root);
s=run_experiments('screen','plan',opts);
assert(numel(s.jobs)==6 && all(cellfun(@(c)numel(c.methods)==23,s.jobs)));
assert(all(cellfun(@(c)c.cases.rank==5 && c.datasets==10 && c.starts==10 && ...
    c.stop_tolerance==1e-6 && ~c.halpern_safeguard,s.jobs)));
h=run_experiments('highcol','plan',opts);
assert(numel(h.jobs)==2 && all(cellfun(@(c)c.stop_tolerance==1e-4,h.jobs)));
assert(strcmp(h.jobs{1}.source_class_dir,s.jobs{3}.output_dir));
assert(strcmp(h.jobs{2}.source_class_dir,s.jobs{4}.output_dir));
for id=[2 4]
    w=run_experiments(sprintf('inner_c%02d',id),'plan',opts);
    assert(numel(w.jobs)==3 && isequal(cellfun(@(c)c.inner_tolerance,w.jobs),[0.3,0.01,1e-4]));
    assert(all(cellfun(@(c)~c.halpern_safeguard && strcmp(c.source_class_dir,s.jobs{id}.output_dir),w.jobs)));
    w=run_experiments(sprintf('safeguard_c%02d',id),'plan',opts);
    assert(numel(w.jobs)==1 && w.jobs{1}.halpern_safeguard);
    assert(w.jobs{1}.check_interval==5 && w.jobs{1}.safeguard_decrease_fraction==0.1);
    assert(~isempty(w.jobs{1}.source_class_dir));
    w=run_experiments(sprintf('rank25_c%02d',id),'plan',opts);
    c=w.jobs{1};
    assert(c.cases.rank==25 && c.inner_tolerance==0.1 && ~c.halpern_safeguard);
    assert(numel(c.methods)==5+2*(id==2) && isempty(c.source_class_dir));
end
bf=run_experiments('rank25_c04_bf','plan',opts);
af=run_experiments('safeguard_c04_r25','plan',opts);
assert(strcmp(bf.jobs{1}.source_class_dir,c.output_dir));
assert(strcmp(af.jobs{1}.source_class_dir,c.output_dir));
assert(numel(bf.jobs{1}.methods)==1 && ~bf.jobs{1}.halpern_safeguard);
assert(numel(af.jobs{1}.methods)==1 && af.jobs{1}.halpern_safeguard);
assert(~isfolder(root),'Planning must not create any result directories.');
fprintf('Paper preset planning checks passed.\n');
end
