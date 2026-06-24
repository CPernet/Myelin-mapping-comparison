function [R1_parcel1,Ratio_parcel1,ICVF_parcel1,age, gender, TIV, curvature,thickness] = extract_covariate_data(Table,roi)
   
   

   roitable = Table(contains(Table.roi,roi),:);
   R1_parcel1 = roitable.r1_median;
   Ratio_parcel1 = roitable.ratio_median;
   ICVF_parcel1 = roitable.icvf_median;
   age = roitable.AgeAtMRScan;
   genderCell = roitable.Gender;
   TIV = roitable.eTIV;
   curvature = roitable.mean_curvature;
   thickness = roitable.thickness;
   
   gender = NaN(size(genderCell,1),1);
   gender(contains(genderCell,'Female')) = 1;
   gender(contains(genderCell,'Male')) = -1;
end