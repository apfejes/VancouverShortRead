package src.projects.VariationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;

import org.ensembl.datamodel.Exon;

import src.lib.analysisTools.SNP_Analysis;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.projects.VariationDatabase.objects.EnsemblMaps;


/**
 * A series of special queries.
 * @author afejes
 * @version $Revision: 3428 $
 */
//ESCA-JAVA0076:
public class SpecialQueries {

	private static Log_Buffer LB;
	private static PSQLutils psqlu;
	
	private static int PRINT_FREQ = 1000;
	private static int BATCH_SIZE = 1000000;
	
	public SpecialQueries(Log_Buffer log_buffer, PSQLutils psqlutil) {
		LB = log_buffer;
		psqlu = psqlutil;
	}
	
	
	public void close() {
		LB = null;
		psqlu = null;
	}
	
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param sample1			which libraries to look in.
 	 * @param sample2			which libraries to look in.
	 * @return 					ArrayList<SNV> - a list of all of the SNV's found.
	 * 							Note: - overwriting SNV cancer count with total count of libraries.
	 */
	public ArrayList<SNP> get_snps_siblings_homozygous(String sample1, String sample2) { 
		
		int sample1_id = psqlu.get_library_id(sample1);
		int sample2_id = psqlu.get_library_id(sample2);
		int max_records = SNPsInRegion.get_max_snpid();
		
		String Query1 = 
			 "select a.snp_id, c.chromosome, c.position, c.canonical, c.observed, d.lib_count from " +  
				"(select snp_id from observations as z " +
						"where (z.variation_obs/cast(z.coverage as float) >= 0.9) " +
						"and z.library_id = " + sample1_id + " and z.snp_id >= ? and z.snp_id <= ? ) as a, " +
				"(select snp_id from observations as y " +
						"where (y.variation_obs/cast(y.coverage as float) >= 0.9) " +
						"and y.library_id = " + sample2_id + " and y.snp_id >= ? and y.snp_id <= ? ) as b, " +
				"snp as c, " +  
				"(select x.snp_id, count(x.library_id) as lib_count " +
						"from observations as x where x.snp_id >= ? " +
						"and x.snp_id <= ? group by snp_id ) as d " +  
			"where a.snp_id >= ? and a.snp_id <= ? " +
			"and a.snp_id = b.snp_id and a.snp_id = c.snp_id " +
			"and a.snp_id = d.snp_id and d.lib_count < 20";
			
		//LB.debug(Query1);
		PreparedStatement psa = psqlu.ps_create(Query1);
		ArrayList<SNP> t = new ArrayList<SNP>();
		
		int start = 1;
		int end = BATCH_SIZE;
		int count = 0;
		
		while (start < max_records) {
			PSQLutils.ps_set_param(psa, 1, start);
			PSQLutils.ps_set_param(psa, 3, start);
			PSQLutils.ps_set_param(psa, 5, start);
			PSQLutils.ps_set_param(psa, 7, start);
			if (end > max_records) {
				end = max_records;
			}
			PSQLutils.ps_set_param(psa, 2, end);
			PSQLutils.ps_set_param(psa, 4, end);
			PSQLutils.ps_set_param(psa, 6, end);
			PSQLutils.ps_set_param(psa, 8, end);
			LB.notice("Processing records " + start + " to "+ end);
			ResultSet rsa  = PSQLutils.ps_get_resultset(psa);
			while (PSQLutils.do_next(rsa)) {
				count++;
				if (count % PRINT_FREQ == 0) {
					LB.notice(count + " records - start @ " + start + " and max @ " + max_records);
				}
				int snp_id = PSQLutils.get_field_Integer(rsa, "snp_id");
				String chr = PSQLutils.get_field_String(rsa, "chromosome");
				int pos = Integer.valueOf(PSQLutils.get_field_String(rsa, "position"));
				char canonical = PSQLutils.get_field_String(rsa, "canonical").charAt(0);
				char observed = PSQLutils.get_field_String(rsa, "observed").charAt(0);
				int total = Integer.valueOf(PSQLutils.get_field_String(rsa, "lib_count")); 
				
				/*overwriting cancer count with total count of libraries.*/
				//SNV v = new SNV(chr, pos, observed, canonical, snp_id, total, 0);
				SNP v = new SNP(chr, pos, observed, canonical, -1 /*obs_snp*/, -1 /*obs_ref*/,
						-1 /*total*/, -1 /*misc*/, -1d /*quality*/, -1 /*hetrozygous*/, snp_id, 
						total /*cancer_count*/, 0 /*normal_count*/, -1 /*aligner_id*/);  						
				t.add(v);
			}
			PSQLutils.close_resultset(rsa);	
			start = 1 + end;
			end += BATCH_SIZE;
		}
		PSQLutils.ps_close(psa);		
		return t;
	}
	
	
	
	
	// ESCA-JAVA0138:
	/**
	 * 
	 * The code looks for compound heterozygous mutations in two siblings with no other family member information.
	 * Mode 1: where it's a different SNP between the two siblings.
	 * Mode 2: Where it's the same snp in both siblings.
	 * 
	 * @param sample1			which libraries to look in.
 	 * @param sample2			which libraries to look in.
 	 * @param fo_mode1				output of report for mode 1.
 	 * @param fo_mode2				output of report for mode 2
 	 * @param map 				EnsemblMaps object
	 */
	public/* ArrayList<SNV> */void get_snps_siblings_compound_het1(
			String sample1, String sample2, FileOut fo_mode1, FileOut fo_mode2, EnsemblMaps map) { 
		int sample1_id = psqlu.get_library_id(sample1);
		int sample2_id = psqlu.get_library_id(sample2);
		int max_records = SNPsInRegion.get_max_snpid();
		
		ArrayList<Integer> snps_sample1 = new ArrayList<Integer>();
		ArrayList<Integer> snps_sample2 = new ArrayList<Integer>();
		ArrayList<SNP> base_sample1 = new ArrayList<SNP>();
		ArrayList<SNP> base_sample2 = new ArrayList<SNP>();
				
	//	ArrayList<SNV> t = new ArrayList<SNV>();
		String query_sample1 = "select distinct z.snp_id from observations as z, " +
						"(select x.snp_id, count(x.library_id) as lib_count " +
						"from observations as x where x.snp_id >= ? " +
						"and x.snp_id <= ? group by snp_id ) as d  " +
						"where " +
//						"(z.variation_obs/cast(z.coverage as float) <= 0.8) and " +
						"z.library_id = " + sample1_id + " and z.snp_id = d.snp_id and d.lib_count < 10";
		String query_sample2 = "select distinct z.snp_id from observations as z, " +
						"(select x.snp_id, count(x.library_id) as lib_count " +
						"from observations as x where x.snp_id >= ? " +
						"and x.snp_id <= ? group by snp_id ) as d  " +
						"where " +
//						"(z.variation_obs/cast(z.coverage as float) <= 0.8) and " +
						"z.library_id = " + sample2_id + " and z.snp_id = d.snp_id and d.lib_count < 10";		
		//LB.debug(Query1);
		PreparedStatement psa1 = psqlu.ps_create(query_sample1);
		PreparedStatement psa2 = psqlu.ps_create(query_sample2);

		
		int start = 1;
		int end = BATCH_SIZE;
		
		while (start < max_records) {
			
			

			if (end > max_records) {
				end = max_records;
			}
		
			PSQLutils.ps_set_param(psa1, 1, start);
			PSQLutils.ps_set_param(psa1, 2, end);
			LB.notice("Processing records (sample 1) " + start + " to "+ end);
			ResultSet rsa1 = PSQLutils.ps_get_resultset(psa1);
			while (PSQLutils.do_next(rsa1)) {
				snps_sample1.add(PSQLutils.get_field_Integer(rsa1, "snp_id"));
			}
			PSQLutils.close_resultset(rsa1);
			
			
			PSQLutils.ps_set_param(psa2, 1, start);
			PSQLutils.ps_set_param(psa2, 2, end);
			LB.notice("Processing records (sample 2) " + start + " to "+ end);
			ResultSet rsa2  = PSQLutils.ps_get_resultset(psa2);

			while (PSQLutils.do_next(rsa2)) {
				snps_sample2.add(PSQLutils.get_field_Integer(rsa2, "snp_id"));
			}
			PSQLutils.close_resultset(rsa2);
			start = 1 + end;
			end += BATCH_SIZE;
		}
		PSQLutils.ps_close(psa1);		
		PSQLutils.ps_close(psa2);

		for (int s : snps_sample1) {
			base_sample1.add(SNPsInRegion.get_snv(s));
		}
			
		for (int s : snps_sample2) {
			base_sample2.add(SNPsInRegion.get_snv(s));
		}

		LB.notice("bases/snps in snp_sample1:  " + base_sample1.size());
		LB.notice("bases/snps in snp_sample2:  " + base_sample2.size());	
		
		SNP[] ba1 = base_sample1.toArray(new SNP[base_sample1.size()]);
		Arrays.sort(ba1);
		base_sample1.clear();
		SNP[] ba2 = base_sample2.toArray(new SNP[base_sample2.size()]);
		Arrays.sort(ba2);
		base_sample2.clear();

		HashMap<String, ArrayList<SNP>> temphm1 = new HashMap<String, ArrayList<SNP>>();
		HashMap<String, ArrayList<SNP>> temphm2 = new HashMap<String, ArrayList<SNP>>();
		HashMap<String, ArrayList<String>> gene_by_chr = new HashMap<String, ArrayList<String>>(); 
		
		
		LB.notice("Building list of genes with changes in sample 1");
		
		for (SNP b : ba1) {

			ArrayList<Exon> exons = map.get_exons(b.get_chromosome(), b.get_position());
			if (exons == null) {
				continue;
			}
			for (Exon e: exons) {
				String gene_name = e.getGene().getDisplayName();
				/* build a list of snps that are found in exons - only intrested in coding snps. */
				if (!temphm1.containsKey(gene_name)) {
					ArrayList<SNP> nal = new ArrayList<SNP>();
					nal.add(b);
					temphm1.put(gene_name, nal);
				} else {
					ArrayList<SNP> nal = temphm1.get(gene_name);
					if (!nal.contains(b)) {
						nal.add(b);
						temphm1.put(gene_name, nal);
					}
					
				}
				/* build a list of gene names by chromosome, to accelerate the analysis */
				if (!gene_by_chr.containsKey(b.get_chromosome())) {
					ArrayList<String> nal = new ArrayList<String>();
					nal.add(gene_name);
					gene_by_chr.put(b.get_chromosome(), nal);
				} else {
					ArrayList<String> nal = gene_by_chr.get(b.get_chromosome());
					if (!nal.contains(gene_name)) {
						nal.add(gene_name);
						gene_by_chr.put(b.get_chromosome(), nal);
					}
				}
				
			}
		}
		
		LB.notice("Building list of genes with changes in sample 2");
		for (SNP b : ba2) {
			ArrayList<Exon> exons = map.get_exons(b.get_chromosome(), b.get_position());
			if (exons == null) {
				continue;
			}
			for (Exon e: exons) {
				String gene_name = e.getGene().getDisplayName();
				//LB.debug(gene_name);
				if (!temphm2.containsKey(gene_name)) {
					ArrayList<SNP> nal = new ArrayList<SNP>();
					nal.add(b);
					temphm2.put(gene_name, nal);
				} else {
					ArrayList<SNP> nal = temphm2.get(gene_name);
					if (!nal.contains(b)) {
						nal.add(b);
						temphm2.put(gene_name, nal);
					}
				}
			}
		}

		LB.notice("Generating output list of genes and snps (mode 1).  writing to " + fo_mode1.get_filename());
		LB.notice("Generating output list of genes and snps (mode 2).  writing to " + fo_mode2.get_filename());
		
		for (String chr : gene_by_chr.keySet()) {
			ArrayList<String> gene_name_list = gene_by_chr.get(chr);
			for (String gene_name : gene_name_list) {
				// ESCA-JAVA0049:
				if (temphm2.containsKey(gene_name)) {
					ArrayList<SNP> in1 = new ArrayList<SNP>();
					ArrayList<SNP> in2 = new ArrayList<SNP>();
					ArrayList<SNP> inboth = new ArrayList<SNP>();
					
					ArrayList<SNP> all1 = temphm1.get(gene_name);
					ArrayList<SNP> all2 = temphm2.get(gene_name);
	
					for (SNP b1 : all1)  {				//mode 2
						for (SNP b2: all2) {
							if (b2.compareTo(b1) == 0) {
								inboth.add(b1);
							}
						}
					}
					
					
					for (SNP b1 : all1)  {				//mode 1
						boolean same = false;
						for (SNP b2 : all2) {
							if (b2.compareTo(b1) == 0) {
								same = true;
								continue;
							}
						}
						if (!same) {
							in1.add(b1);
						}
					}
					
					// ESCA-JAVA0049:
					for (SNP b2 : all2)  {				//mode 1
						boolean same = false;
						for (SNP b1 : all1) {
							if (b1.compareTo(b2) == 0) {
								same = true;
								continue;
							}
						}
						if (!same) {
							in2.add(b2);
						}
					}
					
					// ESCA-JAVA0049:
					if (!in1.isEmpty() && !in2.isEmpty()) {		//mode 1
						LB.notice("Composite Heterozygote found in " + gene_name);
						fo_mode1.writeln(gene_name);
						for (SNP b : in1)  {
							fo_mode1.writeln("set1: " + b.toString());
							ArrayList<Exon> exons = map.get_exons(b.get_chromosome(), b.get_position());
							ArrayList<String> summaries = SNP_Analysis.is_coding(LB, exons, b.get_chromosome(), b.get_position(), 
									b.get_snp_cannonical(), b.get_new_base());
							for (String s : summaries) {
								fo_mode1.writeln(s);		
							}
						}
						for (SNP b : in2)  {					//mode 1
							fo_mode1.writeln("set2: " + b.toString());	
							ArrayList<Exon> exons = map.get_exons(b.get_chromosome(), b.get_position());
							ArrayList<String> summaries = SNP_Analysis.is_coding(LB, exons, b.get_chromosome(), b.get_position(), 
									b.get_snp_cannonical(), b.get_new_base());
							for (String s : summaries) {
								fo_mode1.writeln(s);	
							}
						}
					}
					if (!inboth.isEmpty()) {					//Mode 2
						ArrayList<String> candidates = new ArrayList<String>();
						int num_uniq = 0 ;
						for (SNP b : inboth)  {
							boolean added = false;
							ArrayList<Exon> exons = map.get_exons(b.get_chromosome(), b.get_position());
							ArrayList<String> summaries = SNP_Analysis.is_coding(LB, exons, b.get_chromosome(), b.get_position(), 
									b.get_snp_cannonical(), b.get_new_base());
							for (String s : summaries) {
								if (s.startsWith("ns:")) {
									candidates.add(s);
									added = true;
								}	
							}
							if (added) {
								num_uniq += 1;
							}
						}
						if (num_uniq > 1) {
							fo_mode2.writeln(gene_name);
							for (String s : candidates) {
								fo_mode2.writeln("\t" + s);
							}
						}
					}
				}
			}
		}

		/*return t;*/
	}
	
	
	/**
	 * This query is a special "one off" script used for analysis of a dataset
	 * for COPD. This was run on a special instance of the database called
	 * "COPD_Variations". However, it may provide a useful template for further
	 * special queries.
	 * 
	 * @param fo
	 */
	
	public void copd(FileOut fo) {
		String query_main = "select distinct snp_id, variation_obs from observations " +
				"where library_id = 18 and snp_id >= ? and snp_id <= ?";
		
		String[] lib_names = {"10", "11", "12", "13", "14", "15", "16"};		
		
		PreparedStatement psm = psqlu.ps_create(query_main);
		PreparedStatement[] ps = new PreparedStatement[7];
		for (int y = 0; y < lib_names.length; y++) {
			ps[y] = psqlu.ps_create("select variation_obs from observations where library_id = " 
					+ lib_names[y] + " and snp_id = ?");
		}
		
		int max_records = SNPsInRegion.get_max_snpid();

		int start = 1;
		int end = BATCH_SIZE;
		int count = 0;
		while (start < max_records) {
			if (end > max_records) {
				end = max_records;
			}
			PSQLutils.ps_set_param(psm, 1, start);
			PSQLutils.ps_set_param(psm, 2, end);
			LB.notice("Processing records " + start + " to "+ end);
			ResultSet rsm = PSQLutils.ps_get_resultset(psm);
			while (PSQLutils.do_next(rsm)) {
				count++;
				if (count % PRINT_FREQ == 0) {
					LB.notice(count + " records - start @ " + start + " and max @ " + max_records);
				}
				int[] Var_array = new int[7];
				int snp_id = PSQLutils.get_field_Integer(rsm, "snp_id");
				int var_obs_main =  PSQLutils.get_field_Integer(rsm, "variation_obs");
				SNP b = SNPsInRegion.get_snv(snp_id);
				 // ESCA-JAVA0049:
				for (int x = 1; x < Var_array.length; x++) {
					PSQLutils.ps_set_param(ps[x], 1, snp_id);
					ResultSet rs1 = PSQLutils.ps_get_resultset(ps[x]);
					if (PSQLutils.do_next(rs1))	{
						Var_array[x] = PSQLutils.get_field_Integer(rs1, 1);
					} else {
						Var_array[x] = 0;
					}
					PSQLutils.close_resultset(rs1);
				}
				StringBuffer sb = new StringBuffer();
				sb.append(snp_id + "\t" + b.get_chromosome() + "\t" + b.get_position());
				sb.append("\t" + var_obs_main);
				for (int v : Var_array) {
					sb.append("\t" + v);
				}
				fo.writeln(sb.toString());
			}
			PSQLutils.close_resultset(rsm);
			start = 1 + end;
			end += BATCH_SIZE;
		}
	}
	
	
	
	
	
	
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param father			phenotype - no disease
 	 * @param mother			phenotype - no disease
 	 * @param child				phonotype - with disease
	 * @return 					ArrayList<SNV> - a list of all of the SNV's found.
	 * 							Note: - overwriting SNV cancer count with total count of libraries.
	 */
	public ArrayList<SNP> get_snps_family(String father, String mother, String child) { 
		
		int father_id = psqlu.get_library_id(father);
		int mother_id = psqlu.get_library_id(mother);
		int child_id = psqlu.get_library_id(child);
		int max_records = SNPsInRegion.get_max_snpid();
		
		String Query1 = "select a.snp_id, d.chromosome " +
				"from observations as a, observations as b, observations as c, snp as d " +
				"where a.variation_obs/cast(a.coverage as float) >= 0.9 " +
				"and b.variation_obs/cast(b.coverage as float) <= 0.9 " +
				"and c.variation_obs/cast(c.coverage as float) <= 0.9 " +
				"and a.snp_id = b.snp_id and a.snp_id = c.snp_id " +
				"and a.library_id = " + child_id + " " + 
				"and b.library_id = " + mother_id + " " +
				"and c.library_id = " + father_id + " " +
				"and d.snp_id = a.snp_id;";
		
		Query1 = Query1.concat(" and a.snp_id >= ? and a.snp_id <= ? order by c.chromosome");
		//LB.debug(Query1);
		PreparedStatement psa = psqlu.ps_create(Query1);
		ArrayList<SNP> t = new ArrayList<SNP>();
		
		int start = 1;
		int end = BATCH_SIZE;
		int count = 0;
		
		while (start < max_records) {
			
			end = (end > max_records) ? max_records : end;
			PSQLutils.ps_set_param(psa, 1, start);
			PSQLutils.ps_set_param(psa, 2, end);
			ResultSet rsa = PSQLutils.ps_get_resultset(psa);

			while (PSQLutils.do_next(rsa)) {
				count++;
				if (count % PRINT_FREQ == 0) {
					LB.notice(count + " records - start @ " + start + " and max @ " + max_records);
				}
				int snp_id = PSQLutils.get_field_Integer(rsa, "snp_id");
				
				String chr = PSQLutils.get_field_String(rsa, "chromosome");
				int pos = Integer.valueOf(PSQLutils.get_field_String(rsa, "position"));
				char canonical = PSQLutils.get_field_String(rsa, "canonical").charAt(0);
				char observed = PSQLutils.get_field_String(rsa, "observed").charAt(0);
				int total = Integer.valueOf(PSQLutils.get_field_String(rsa, "lib_count")); 
				
				/*overwriting cancer count with total count of libraries.*/
				//SNV v = new SNV(chr, pos, observed, canonical, snp_id, total, 0);
				SNP v = new SNP(chr, pos, observed, canonical, -1 /*obs_snp*/, -1 /*obs_ref*/,
						-1 /*total*/, -1 /*misc*/, -1d /*quality*/, -1 /*hetrozygous*/, snp_id, 
						total /*cancer_count*/, 0 /*normal_count*/, -1 /*aligner_id*/);
				t.add(v);
			}
			PSQLutils.close_resultset(rsa);	
			start = 1 + end;
			end += BATCH_SIZE;
		}
		PSQLutils.ps_close(psa);		
		return t;
	}
	
	
	
}
