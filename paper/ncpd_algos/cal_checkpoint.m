% CALCULATE THE ACTIVATION OF SAFEGUARD STEPS
sumcheckHFA=zeros(1,20);
sumcheckHFB=zeros(1,20);
for i = 1:20
    sumcheckHFA(i)=sum(check_recordHFAEBF{i});
    sumcheckHFB(i)=sum(check_recordHFBEBF{i});
end
