/* Adapted from "Question 2 code/q2_kmedoids.sas" in
   rianhendrik/MVA880_Examination_code. Original reads sasuser.exam_scores (a
   PCA-reduced representation of 16x16 handwritten-digit images, exam-supplied)
   and sasuser.exam_digits (the raw 256-pixel images, used only for a heatmap
   of the average cluster image at the end) and runs a from-scratch PROC IML
   k-medoids clustering. We substitute a small synthetic low-dimensional score
   matrix (10 points x 3 components, 2 well-separated groups) for exam_scores
   and drop the closing heatmap block (it only visualizes exam_digits and does
   not exercise additional clustering logic); the kmedoids_clus module itself
   is unchanged from the original. */

data exam_scores;
   call streaminit(2026);
   array c[3];
   do grp = 1 to 2;
      do rep = 1 to 5;
         c1 = rand("Normal", grp*12, 1.0);
         c2 = rand("Normal", grp*6, 1.0);
         c3 = rand("Normal", grp*3, 1.0);
         output;
      end;
   end;
   keep c1 c2 c3;
run;

ods html close;
ods html;

proc iml;
use exam_scores;
read all into rd; *rd - reduced digits;

start SetDiag(A, v); *A is the matrix, and v is the value you would like the diagonals to assume;
   diagIdx = do(1,nrow(A)*ncol(A), ncol(A)+1);
   A[diagIdx] = v;             /* set diagonal elements */	
finish;

start kmedoids_clus;

	n = nrow(points);
	d = ncol(points);
	conv = 0;
	count = 0;
	obs = 1:n; *sample the index of the observations for the initial values;
	indices = sample(obs, k, 'WOR');
	inits = points[indices,]; *the inital values, as sampled from the data;

*Assigning each observation to a medoid;
	Fs = 0; R2s = 0;
	iter =1;
	do iter = 1 to 100 while (conv = 0);
		count = count + 1;
		clust_data = inits // points;
		clust_dist = distance(clust_data);
		int = clust_dist[, 1:k]; *int - interest, the part of the distance matrix we are interested in;
		resp_obs = J(nrow(int)-k, 1, .); *subtract k, we are only interested in the datapoints, not the medoids too;
		counter=0;
		do ii = k+1 to nrow(int); 
			counter = counter+1;
			focus = int[ii, ]; resp_obs[counter] = focus[>:<]; *resp - responsibilities; 
		end;

		new_medoids = J(k, d, .); wcd_k = J(k, 1, .);

		do j = 1 to k;
			cluster_j = loc(resp_obs = j);
			points_j = points[cluster_j,]; *values in this cluster;
			len = nrow(points_j); *size of this cluster;
			dist_j = distance(inits[j,]//points_j); *this distance matrix is only used to find the location of the current medoid of the jth cluster;
			call SetDiag(dist_j, 99999);
			current_medoid = loc(dist_j[,1] = 0)-1;
			*Searching for a better mode, with a lower cost using dist_j2;
			dist_j2 = distance(points_j);
			t = inits[j,]; tt = points_j[current_medoid,];
			current_cost = ssq(dist_j2[,current_medoid]);
			other_costs = J(nrow(dist_j2), 1, .);
			do i = 1 to nrow(dist_j2);
				other_costs[i] = ssq(dist_j2[,i]);
			end;
			min_cost_obs = other_costs[>:<]; *the observation which, if it were the medoid, would have the lower cost;
			new_medoids[j,] = points_j[min_cost_obs,];
			wcd_k[j] = other_costs[min_cost_obs];
		end;

	*Calculating clustering metrics, and checking convergence;
			
		overall_mean = J(1, d, .); *here d denotes dimensions of the dataset;
		do i = 1 to d;
			overall_mean[,i] = points[+,i]/n;
		end;

	*Total deviation;
		td_data = overall_mean // points;
		td_dists = distance(td_data)[, 1]; *We are only interested in the first column, the distance between the centroid and all the individual obervations;
		T = td_dists`*td_dists; *This is the sum of squared distances of each observation from the overall mean; 
		W = sum(wcd_k); B = T - W; tt = W + B;
		c = k;
		r2 = B/T; F = (B/(k - 1))/(W/(n - k)); 
		R2s = R2s//r2; Fs = Fs//F;

		if new_medoids = inits then conv = 1; 
								 else conv = 0;
		if pr = 1 then print iter inits new_medoids ,, W B T tt ,, r2 F;
		inits = new_medoids;
	end;
	
finish;

points = rd;
n = nrow(points);
d = ncol(points); *number of variables in dataset;
k = 2; *number of clusters we want;
random = 'obs'; *random inital points selected from observations; *K-means, random points. K-medoids - random from observations;
conv = 0; count = 0; pr = 1; *conv must be 0, and will become 1 if the centroids converge. Then, the while loop will stop.;
call kmedoids_clus;

*Determining the observations in each cluster;

print resp_obs;

quit;
