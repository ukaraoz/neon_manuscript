# running hmmscan for the additional hmms not covered in microtrait
# the set was constructed for soil-warming paper from metabolic, dove et al., storage compounds etc.
# the notes on them are under /Users/ukaraoz/Work/soil-column-warming/mg/additional_hmms
# /global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/
# hmmsearch --domtblout test.domtblout --cpu 5 --noali --cut_tc all_additional_hmms.hmm ${faa_file}
hmm_kofam_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/kofam.hmm"
hmm_kofam_add_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/kofam_add.hmm"
hmm_TIGR_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/TIGR.hmm"
hmm_custom_HMMER3_b_built_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/custom_HMMER3_b_built.hmm"
hmm_custom_HMMER3_f_built_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/custom_HMMER3_f_built.hmm"
hmm_dbCAN_file=/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/dbCAN-HMMdb-V13.txt
hmm_nosZtry_file=/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/nosZ_testing.hmm
hmm_K00376_wTClower_file=/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/nosZ_K00376_wTClower.hmm

binning_base="/global/homes/u/ukaraoz/m4915/ersynthesis/results/all-binning"
bins_faa_dir=${binning_base}"/microtrait/pooled_bins_comp50cont25_wneoncoassembly_isolates"
#bins_list_file=${binning_base}"/pooled_bins_comp50cont25_wneoncoassembly.ids.txt"
bins_list_file="/global/homes/u/ukaraoz/ertraits/all-binning/microtrait/additional_hmms/todo"

# cat /global/homes/u/ukaraoz/m3260/microtrait-hmm/hmm-final/version2_updates/diamond_mxa_PQQ_xoxF_coxL/renamedwTC/diamond_mxa_PQQ_xoxF_coxL.hmm \
#/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/all_additional_hmms_v2.hmm > \
#/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/all_additional_hmms_v3.hmm
hmm_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/all_additional_hmms_v4.hmm"
#hmm_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/jaffe_rubisco_all_profiles.hmm"
# a test fasta file
# /global/homes/u/ukaraoz/soil-column-warming/binning/microtrait/3300044962.031_sub.prodigal.faa
#bins_list_file="/global/homes/u/ukaraoz/soil-column-warming/binning/pooled_bins.ids.todo.txt"
outdir=${binning_base}"/microtrait/additional_hmms/domtblout.out"
readarray -t bins < ${bins_list_file}
for bin in "${bins[@]}"
do
    #echo hmmsearch --domtblout ${outdir}"/"all_${hmm}_align.domtblout --cpu 4 --noali --cut_tc ${hmm_base}"/"${hmm}".hmm" ${input}
    bins_faa_file=${bins_faa_dir}"/"${bin}".prodigal.faa"
    #echo ${bin}
    #echo hmmsearch --domtblout ${outdir}"/"${bin}.kofam.domtblout --cpu 5 --noali --cut_tc ${hmm_kofam_file} ${bins_faa_file} ">" /dev/null
    #echo hmmsearch --domtblout ${outdir}"/"${bin}.TIGR.domtblout --cpu 5 --noali --cut_tc ${hmm_TIGR_file} ${bins_faa_file} ">" /dev/null
    #echo hmmsearch --domtblout ${outdir}"/"${bin}.custom_HMMER3_b_built.domtblout --cpu 5 --noali --cut_tc ${hmm_custom_HMMER3_b_built_file} ${bins_faa_file} ">" /dev/null
    #echo hmmsearch --domtblout ${outdir}"/"${bin}.custom_HMMER3_f_built.domtblout --cpu 5 --noali --cut_tc ${hmm_custom_HMMER3_f_built_file} ${bins_faa_file} ">" /dev/null
    #echo hmmsearch --domtblout ${outdir}"/"${bin}.dbCAN.domtblout --cpu 5 --noali ${hmm_dbCAN_file} ${bins_faa_file} ">" /dev/null
    command="hmmsearch --domtblout "${outdir}"/"${bin}".all_additional_hmms_v4.domtblout --cpu 5 --noali --cut_tc "${hmm_file}" "${bins_faa_file}" > /dev/null"
    echo $command
done

#hmm_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/nosZ_investigation/Schacksen_nosZ_hmm-HMMER3f.hmm"
#for bin in "${bins[@]}"
#do
#    #echo hmmsearch --domtblout ${outdir}"/"all_${hmm}_align.domtblout --cpu 4 --noali --cut_tc ${hmm_base}"/"${hmm}".hmm" ${input}
#    bins_faa_file=${bins_faa_dir}"/"${bin}".prodigal.faa"
#    hmmsearch --domtblout ${outdir}"/"${bin}.Schacksen_nosZ_hmm.domtblout --cpu 5 --noali ${hmm_file} ${bins_faa_file} > /dev/null
#done


# process DBCAN outputs with the DBCAN script "hmmscan-parser-fromdbCAN.sh"
# for bin in "${bins[@]}"
# do
#     #echo hmmsearch --domtblout ${outdir}"/"all_${hmm}_align.domtblout --cpu 4 --noali --cut_tc ${hmm_base}"/"${hmm}".hmm" ${input}
#     echo /global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmmscan-parser-fromdbCAN.sh ${outdir}"/"${bin}.dbCAN.domtblout > ${outdir}"/"${bin}.dbCAN_thresholded.txt
# #     hmmsearch --domtblout ${outdir}"/"all_${hmm}.domtblout --cpu 4 --noali ${hmm_base}"/"${hmm}".hmm" ${input}
# done


