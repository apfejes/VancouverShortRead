package src.projects.MutationAnalysis;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.Ensembl;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.Iterators.GenericVariationAnnotationItr;
import src.projects.MutationAnalysis.Utils.AnnotationDButils;
import src.projects.MutationAnalysis.Utils.VariationUtils;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.MutationAnalysis.objects.Constants;
import src.projects.MutationAnalysis.objects.TumorControlAlignmentRecord;
import src.projects.MutationAnalysis.objects.VariationAnnotationRecord;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.libs.PSQLutils;
import src.projects.VariationDatabase.libs.VariationDButils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

/**
 * 
 * @author alirezak
 * @version 1.0
 */

public class ClusterVariations {


	//	private static final double P_VALUE_THRESHOLD = -5;
	private static final int MAX_VARIATION_DIST_IN_CLUSTER = 1;
	private static String output;
	private static String input;
	private static String psqlFile;
	private static String confFile;
	private static int minClusterLibraries; //minimum number of mutated libraries in a cluster
	private static String variationDatabase;
	private static String annotationDatabase;
	private static String sampleMapFile;
	private static String format;
	private static String header;
	private static HashSet<String> excludeAnnotations;	//exclude the mutations in the annotation specified.
	
	/**
	 * protocol of the libraries to be included in the analysis eg. Genome, Transcriptome, Exon_Capture. 
	 * If null all libraries are considered
	 */
	private static String protocol; 
	//maps a library id to its cancer group (eg. HS2397 -> lymphoma)
	private static HashMap <String, String> libraryCancerGroupMap = null; 

	//maps a library id to its cancer group (eg. lymphoma -> {HS1398, HS2380, HS4900})
	private static HashMap <String, HashSet <String> > cancerGroupLibrariesMap = null;
	// list of cancer group names
	private static HashSet <String> cancerGroupNames = null; 
	//private static HashMap <String, Integer> cancerLibraryCount= null; 

	/**
	 * Variation clustered by location. Each cluster is a set of variation indexes and the set of unique libraries
	 * that the variations exist in.
	 * eg.
	 * cluster_1: {(v1,v2,v4,v5), (HS387,HS3970, HS0900))} 
	 */
	private static ArrayList <Tuple <ArrayList <Integer>, String>> variationClustersByLocation;

	/**
	 * Maps an annotation class (eg. promoter_id) to the set of variations that are contained in it. 
	 * The ArrayList <Integer> is a set of variationClusters (i.e. each index points to an element in the variationClustersByLocation)
	 */
	private static HashMap <Integer , ArrayList <Integer>> variationClustersByAnnotations;

	/**
	 * Maps an annotation class (eg. promoter_id) to the set of variations that are contained in it. 
	 * Unlike the variationClustersByAnnotations the set of indexes here does not point to the variation cluster but rather variations itself.
	 */
	private static HashMap <Integer , ArrayList <Integer>> nonSynVariationClustersByAnnotations;

	/**
	 * Maps an annotation class (eg. promoter_id) to the set of variations that are contained in it. 
	 * Unlike the variationClustersByAnnotations the set of indexes here does not point to the variation cluster but rather variations itself.
	 */
	private static HashMap <Integer , ArrayList <Integer>> codingVariationClustersByAnnotations;


	private static final int MIN_SAMPLE_PER_CANCER_GROUP = 5;



	//set of input variation
	private static ArrayList <VariationAnnotationRecord> variationSet;
	/**
	 * A list of most recurrent variation clusters for each cancer group represented as 
	 * <score, list_of_variation_indexes_in_variationSet>
	 * Since we store most recurrent variation clusters we need to store a HashSet of variation indexes. 
	 * The score is simply the number of samples that contain a variation in the cluster.
	 * 
	 * cancer_group -> list of recurrent mutation clusters.
	 */


	private static final int MIN_LIBRARIES_PER_CLUSTER_BY_LOCATION = 1;

	/**
	 * mapping of annotation id to its display name
	 */
	private static HashMap <Integer, String> annotationIdNameMap;

	private static Log_Buffer LB;
	private static PSQLutils psqlu;

	/**
	 * Maps a tumor library to its matching control
	 */

	private static String libraryTable = "library";
	private static String sampleTable = "sample";
	private static boolean foundCosmitVariation = false;
	private static PSQLutils psqluAnnDB;
	private static String ClassifyingField; //which field used for classifying cancer type (eg. tissue? type? sub_type?)
	private static String [] cancerType;
	//private static boolean unformattedInput = true; //when the input variation format does not follow the standard, in this case the first 7 field indicate the position of the variation and the rest of the columns are added as comment.
	private ClusterVariations(){}


	static final Comparator< Tuple <Integer, StringBuffer>> ORDER_BUFFER =
		new Comparator<Tuple <Integer, StringBuffer>>() {
		public int compare(Tuple <Integer, StringBuffer>e1, 
				Tuple <Integer, StringBuffer> e2) {
			return e2.get_first() - e1.get_first();
		}
	};

	static final Comparator< Tuple<Integer, Integer>> ORDER_TUPLE_INTEGER =
		new Comparator<Tuple<Integer, Integer>>() {
		public int compare(Tuple<Integer, Integer> e1, 
				Tuple<Integer, Integer> e2) {
			return e2.get_second() - e1.get_second();
		}
	};

	static final Comparator< Tuple<String, Integer>> ORDER_TUPLE_STRING_INTEGER =
		new Comparator<Tuple<String, Integer>>() {
		public int compare(Tuple<String, Integer> e1, 
				Tuple<String, Integer> e2) {
			return e2.get_second() - e1.get_second();
		}
	};

	static final Comparator< TumorControlAlignmentRecord> ORDER_SIGNIFICANT_VARIATIONS =
		new Comparator<TumorControlAlignmentRecord>() {
		public int compare(TumorControlAlignmentRecord e1, 
				TumorControlAlignmentRecord e2) {
			float s1 = 0, s2 = 0;
			if (e1.getControlAlignmentRecord().getCoverage() > 5){
				float p1 = e1.getControlAlignmentRecord().getVariationObsCount() / 
				(float) e1.getControlAlignmentRecord().getCoverage();
				float p2 = e1.getTumorAlignmentRecord().getVariationObsCount() / 
				(float) e1.getTumorAlignmentRecord().getCoverage();
				s1 = p2 - p1;
			} else{
				s1 = 0;
			}

			if (e2.getControlAlignmentRecord().getCoverage() > 5){
				float p1 = e2.getControlAlignmentRecord().getVariationObsCount() / 
				(float) e2.getControlAlignmentRecord().getCoverage();
				float p2 = e2.getTumorAlignmentRecord().getVariationObsCount() / 
				(float) e2.getTumorAlignmentRecord().getCoverage();
				s2 = p2 - p1;
			} else{
				s2 = 0;
			}


			return (int) (s2 - s1);
		}
	};


	static final Comparator< Tuple<Integer, HashSet <VariationAnnotationRecord>>> ORDER_RECURENT_MUTATIONS=
		new Comparator<Tuple<Integer, HashSet <VariationAnnotationRecord>>> () {
		public int compare(Tuple<Integer, HashSet <VariationAnnotationRecord>> e1, 
				Tuple<Integer, HashSet <VariationAnnotationRecord>> e2) {
			return e2.get_first() - e1.get_first();
		}
	};
	private static final int MAX_ADJ_MUTATION_IN_CLUSTER = 1000;

	private static void loadTargetSamplesFromFile(String fileName){

		//maps a library id to its cancer group (eg. HS2397 -> lymphoma)
		libraryCancerGroupMap = new HashMap <String, String> (); 

		//maps a library id to its cancer group (eg. lymphoma -> {HS1398, HS2380, HS4900})
		cancerGroupLibrariesMap = new HashMap <String, HashSet <String> > ();
		// list of cancer group names
		cancerGroupNames = new HashSet <String> ();

		FileIn in = new FileIn (LB, fileName, "\t", false);

		String [] line = null;

		while ((line = in.get_next()) != null){
			//cancer_type   lib1,lib2,...

			if (line.length < 2){
				continue;
			}
			if (cancerGroupNames.contains(line[0])){
				LB.error(line[0] + " has been processed before");
				LB.die();
			}
			cancerGroupNames.add(line[0]);
			cancerGroupLibrariesMap.put(line[0], new HashSet<String> ());
			for (String lib:line[1].split(",")){
				cancerGroupLibrariesMap.get(line[0]).add(lib);
				libraryCancerGroupMap.put(lib, line[0]);
			}
		}
		for (String k:cancerGroupLibrariesMap.keySet()){
			LB.debug(k+":" + cancerGroupLibrariesMap.get(k).size());
			LB.debug("\t" + Utils.stringArrayToString(cancerGroupLibrariesMap.get(k), ","));
		}
		in.close();
	}

	/**
	 * loading cancer group map
	 * cancer group maps a library id to its cancer group (eg. HS2397 -> lymphoma)
	 * @param protocol
	 */
	private static void loadTargetSamples (String protocol){
		libraryCancerGroupMap = new HashMap <String, String> ();
		cancerGroupNames = new HashSet <String> ();

		ArrayList <String> targetLibs = new ArrayList <String> ();
		String q = "";
		if (protocol != null && protocol.length() != 0){
			q = "SELECT name FROM " + libraryTable + " WHERE cancer=true AND protocol like '%"+protocol + "%'";
		} else {
			q = "SELECT name FROM " + libraryTable +  " WHERE cancer=true";
		}
		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			targetLibs.add(PSQLutils.get_field_String(rs, "name"));	
		}
		LB.debug( targetLibs.size() + " " + protocol + " libraries identified");
		PSQLutils.close_resultset(rs);
		for (String lib:targetLibs){
			q = "SELECT tissue, type, sub_type, location FROM " + sampleTable + " as s, " + libraryTable + " as l WHERE " +
			"l.sample_id = s.sample_id and l.name = '" + lib + "'";
			rs = psqlu.select_statement(q);
			int count = 0;
			while (PSQLutils.do_next(rs)){
				if (count > 0){
					LB.error("There are more than one sample asscociated with library " + lib);
					LB.die();
				}
				count ++;		
				String tissue = PSQLutils.get_field_String(rs, "tissue");
				String type = PSQLutils.get_field_String(rs, "type");
				String subType = PSQLutils.get_field_String(rs, "sub_type");
				String targetType = null;
				if (ClassifyingField.toLowerCase().equals("tissue")){
					if (tissue != null && tissue .length() != 0){
						targetType = tissue ; 
					} else if (type != null && type.length() != 0){
						targetType = type; 
					} else if (subType != null && subType.length() != 0){
						targetType = subType; 
					}
				} else if (ClassifyingField.toLowerCase().equals("type")){
					if (type != null && type.length() != 0){
						targetType = type; 
					} else if (tissue != null && tissue.length() != 0){
						targetType = tissue; 
					} else if (subType != null && subType.length() != 0){
						targetType = subType; 
					}
				} else if (ClassifyingField.toLowerCase().equals("sub_type")){
					if (subType!= null && subType.length() != 0){
						targetType = subType; 
					} else if (type != null && type.length() != 0){
						targetType = type; 
					} else if (tissue!= null && tissue.length() != 0){
						targetType = tissue; 
					}

				} else {
					LB.error("unknown classifying field");
				}
				if (targetType != null){
					if (cancerType == null ){
						cancerGroupNames.add(targetType);
						libraryCancerGroupMap.put(lib, targetType);			
					} else {
						for (String ct:cancerType){
							if (targetType.equals(ct)){
								cancerGroupNames.add(targetType);
								libraryCancerGroupMap.put(lib, targetType);			
								break;
							}
						}
					}
				} else {
					LB.warning("no target type is associated with " + lib + "\t" + tissue + "\t" + type + "\t" + subType);
				}

			}
			if (count  == 0){
				LB.warning("There is no annotation for " + lib + " in the database (Skipped)");
			}
			PSQLutils.close_resultset(rs);
		}
		//maps cancer group to its library list (i.e. lymphoma -> HS308, HS03894, HS2578,...)

		cancerGroupLibrariesMap = new HashMap <String, HashSet <String>> ();
		for (String cg:cancerGroupNames){
			cancerGroupLibrariesMap.put(cg, new HashSet <String> ());
		}

		for (String lib:libraryCancerGroupMap.keySet()){
			cancerGroupLibrariesMap.get(libraryCancerGroupMap.get(lib)).add(lib);
		}

		ArrayList <String> cgListRev = new ArrayList <String> (cancerGroupLibrariesMap.keySet());
		for (String cg:cgListRev){
			if (cancerGroupLibrariesMap.get(cg).size() < MIN_SAMPLE_PER_CANCER_GROUP){
				//remove cancer groups with little samples
				LB.debug("removing " + cg);
				cancerGroupNames.remove(cg);
				ArrayList <String> cgList = new ArrayList <String> (libraryCancerGroupMap.keySet());
				for (String lib:cgList){
					if (libraryCancerGroupMap.get(lib).contentEquals(cg)){
						libraryCancerGroupMap.remove(lib);
					}
				}
				cancerGroupLibrariesMap.remove(cg);
				continue;
			}

			String libs = "";
			LB.debug(cg + ":" + cancerGroupLibrariesMap.get(cg).size());
			for (String lib:cancerGroupLibrariesMap.get(cg)){
				libs += lib + ",";
			}
			LB.debug("cancer group:" + cg + " libraries:" + libs);
		}
	}

	/**
	 * loading variations in all chromosomes at once.
	 * @param path
	 */
	private static void loadAllVariationSets(String path){
		for (String varFile: Utils.getFilesInDir(path)) {
			String chr = varFile.split("\\.")[0];
			if (!chr.startsWith("chr8")) {
				//the file name prefix for each chromosome file must start with chr
				//continue;
			}
			LB.debug("loading variations for " + chr);
			if (variationSet == null){
				variationSet = new ArrayList <VariationAnnotationRecord>();
			}
			variationSet.addAll(loadAnnotatedVariations(path + "/" + varFile, format));
		}
		Collections.sort(variationSet);
	}

	/**
	 * 
	 * @param varPath
	 * @param output
	 * @param maxPvalue
	 * @param minVarPerCluster
	 * @param minLibsPerCluster
	 */
	private static void clusterAllVariation(String varPath, String output, double maxPvalue, int minVarPerCluster, int minLibsPerCluster){
		HashMap <String,FileOut> out = new HashMap <String, FileOut> ();
		HashMap <String,FileOut> outSummary = new HashMap <String, FileOut> ();
		HashMap <String,FileOut> outTrack = new HashMap <String, FileOut> ();
		for (String cancerType:cancerGroupNames){
			outSummary.put(cancerType, new FileOut (LB, output + "/" + cancerType + ".summary", false));
			out.put(cancerType, new FileOut (LB, output + "/" + cancerType, false));
			outTrack.put(cancerType, new FileOut (LB, output + "/" + cancerType + ".track", false));
			outTrack.get(cancerType).writeln("track type=bedGraph name=\""+cancerType+"_cluster_by_location\" description=\""+cancerType+ "_cluster_by_location" + 
			"\" visibility=full color=250,0,0 altColor=200,0,0 priority=20 autoScale=off alwaysZero=on maxHeightPixels=100:100:50 viewLimits=0:1");

		}
		int clusterNum = 0;
		for (String varFile: Utils.getFilesInDir(varPath)) {
			String chr = varFile.split("\\.")[0];
			if (!chr.startsWith("chr")) {
				//the file name prefix for each chromosome file must start with chr
				continue;
			}
			LB.debug("loading variations for " + chr);
			ArrayList<VariationAnnotationRecord> variations = loadAnnotatedVariations(varPath+"/"+varFile,  format);
			//ArrayList<VariationRecord> variations = new ArrayList <VariationRecord>();
			Collections.sort(variations);
			for (String cancerType:cancerGroupNames){
				for (int i=0; i<variations.size(); i++){
					if (i % 1000 == 0){
						//LB.debug("processed " + i + " variations");
					}
					int j = i+1;
					long start = variations.get(i).getVariation().getStart();
					HashSet <String> libs = new HashSet <String> ();
					HashSet <String> curLibs = new HashSet <String> ();
					for (String l:variations.get(i).getVariation().getLibraryIds().split(",")){
						if (cancerGroupLibrariesMap.get(cancerType).contains(l)){
							curLibs.add(l);
						}
					}
					if (curLibs.size() == 0){
						continue;
					}
					libs.addAll(curLibs);
					for (;j<variations.size();j++){
						curLibs.clear();
						for (String l:variations.get(j).getVariation().getLibraryIds().split(",")){
							if (cancerGroupLibrariesMap.get(cancerType).contains(l)){
								curLibs.add(l);
							}
						}
						if (curLibs.size() == 0){
							continue;
						}
						
						if(variations.get(j).getVariation().getStart() - variations.get(j-1).getVariation().getStart() > MAX_ADJ_MUTATION_IN_CLUSTER){
							break;
						}
						/*
						double  p = (variations.get(j).getVariation().getStart() - start + 1) / (Constants.GENOME_LENGTH);
						//double pv = Math.pow(10, VariationUtils.logBinomialBasedProb(p, Constants.NUM_SUMATIC_SNVS * cancerGroupLibrariesMap.get(cancerType).size(), j - i + 1));
						double pv = VariationUtils.ErfBasedProb(p, Constants.NUM_SUMATIC_SNVS * cancerGroupLibrariesMap.get(cancerType).size(), j - i + 1);
						if (pv > maxPvalue){
							break;
						}
						*/
						libs.addAll(curLibs);
					}


					j --;
					if (j - i + 1 > minVarPerCluster && libs.size() > minLibsPerCluster){
						clusterNum ++;
						//1264812:11|10486010|10487293:UTR:uc001miq.1	neuroblastoma:8(36)
						String header = "NA:" + variations.get(i).getVariation().getChr() + "|" + variations.get(i).getVariation().getStart() + 
						"|" + variations.get(j).getVariation().getEnd() + ":unannotated:cluster_" + clusterNum + "\t" + cancerType + ":" + libs.size() + "(" + (j - i + 1) + ")\t" + 
						Utils.stringArrayToString(libs, ",");
						
						outSummary.get(cancerType).writeln( header );
						outTrack.get(cancerType).writeln("chr"+variations.get(i).getVariation().getChr() + "\t" + variations.get(i).getVariation().getStart() 
								+ "\t" + variations.get(j).getVariation().getEnd() + "\t" + libs.size());
						out.get(cancerType).writeln(header);

						for (int k=i; k<=j; k ++){
							out.get(cancerType).writeln("\t" + variations.get(k).getVariation().toString());
						}
						i = j + 1;
					} 
					
				}
			}
		}
		
		for (String cancerType:cancerGroupNames){
			out.get(cancerType).close();
			outTrack.get(cancerType).close();
			outSummary.get(cancerType).close();
		}

	}

	/**
	 * cluster variations by chromosome.
	 * @param out
	 */
	private static void clusterVariations(String out) {
		/*
		 *Finding cluster of variations that are located closely and exist in at least MIN_LIBRARIES_PER_CLUSTER samples.
		 */
		LB.debug("cluster by location");
		clusterVariationsByLocation();
		clusterVariationsByAnnotations();
		LB.debug("writing results");
		if (foundCosmitVariation){
			LB.debug("cosmic variation found");
		}
		writeClusterVariations(out);
		Utils.creatDirectory(out + "/NON_SYNONYMOUS");
		writeCodingClusterVariations(out + "/NON_SYNONYMOUS", nonSynVariationClustersByAnnotations);

		Utils.creatDirectory(out + "/CODING");
		writeCodingClusterVariations(out + "/CODING", codingVariationClustersByAnnotations);

		Utils.creatDirectory(out + "/BY_LOCATION");
		writeClusterVariationsByLocation(out + "/BY_LOCATION");

		LB.debug("done");
	}

	/**
	 * Cluster variations by location. 
	 * Each variations cluster is a group of variation with pairwise distance less than MAX_VARIATION_DIST_IN_CLUSTER
	 * and the number of unique libraries that the variations exist in at least MIN_LIBRARIES_PER_CLUSTER.
	 * 
	 * Each cluster is a set of variation indexes and the set of unique libraries
	 * that the variations exist in.
	 * eg.
	 * cluster_1: {(v1,v2,v4,v5), (HS387,HS3970,HS0900))}
	 */
	private static void clusterVariationsByLocation() {
		variationClustersByLocation = new ArrayList <Tuple <ArrayList <Integer>, String>> ();
		int lastSnpLoc = -MAX_VARIATION_DIST_IN_CLUSTER;
		int i = 0;
		Tuple <ArrayList <Integer>, String> curGroup = null;
		for (VariationAnnotationRecord v: variationSet){
			int snpLoc = v.getVariation().getStart();
			if (snpLoc - lastSnpLoc > MAX_VARIATION_DIST_IN_CLUSTER){
				//starting a new group. add the last group
				if (curGroup != null && getUniqueLibraryCountInCancerGroup(curGroup.get_second()) >= MIN_LIBRARIES_PER_CLUSTER_BY_LOCATION){
					variationClustersByLocation.add(curGroup);
				}
				ArrayList <Integer> al = new ArrayList <Integer>();
				al.add(i);
				curGroup = new Tuple <ArrayList <Integer>, String> (al, v.getVariation().getLibraryIds());
				lastSnpLoc = snpLoc;

			} else {
				lastSnpLoc = snpLoc;
				// ESCA-JAVA0285: curGroup is never null here
				curGroup.get_first().add(i);
				// ESCA-JAVA0285:curGroup is never null here
				curGroup.set_second(unionLibs (v.getVariation().getLibraryIds(), curGroup.get_second()));
			}
			i++;
		}

		//adding the last cluster
		variationClustersByLocation.add(curGroup);
	}


	/**
	 * for a list of comma separated library counts the number of libraries in each group of cancer and return the result
	 * as a mapping between cancer group name and its count.
	 * @param libraryIds
	 * @return
	 */
	private static int getUniqueLibraryCountInCancerGroup(
			String libraryIds) {

		HashSet <String> libs = new HashSet <String> ();

		for (String lib:libraryIds.split(",")){
			if (libraryCancerGroupMap.containsKey(lib) ){
				if (!libs.contains(lib)){
					libs.add(lib);
				}
			}
		}
		return libs.size();
	}



	private static String unionLibs(String lib1, String lib2) {
		HashSet <String> u = new HashSet <String> ();
		for (String l:lib1.split(",")){
			u.add(l);
		}
		for (String l:lib2.split(",")){
			if (!u.contains(l)){
				u.add(l);
			}
		}
		String ret = "";
		for (String l:u){
			if (ret.length() == 0){
				ret = l;
			} else {
				ret += "," + l;
			}
		}
		return ret;
	}
	/**
	 * The "variationClustersByAnnotation" stores the clusters by annotation for each group of cancer . 
	 * The cluster by annotations is stored as a map from the annotation_id to the list of (variations, p-value) pair.
	 * Eg. Cancer group "lymphoma" ->
	 * 								"gene_x" ->
	 * 										(v1, p1), (v2, p2), ...
	 * 								"utr_y" ->
	 * 									(v1, p1), (v2, p2), ...
	 * 
	 */

	private static void clusterVariationsByAnnotations() {
		variationClustersByAnnotations = new HashMap <Integer , ArrayList <Integer>> ();
		nonSynVariationClustersByAnnotations = new HashMap <Integer , ArrayList <Integer>> ();
		codingVariationClustersByAnnotations = new HashMap <Integer , ArrayList <Integer>> ();
		annotationIdNameMap = new HashMap <Integer, String> ();
		HashSet <Integer> foundAnnotations = new HashSet <Integer> ();
		HashSet <Integer> foundNonsynAnnotations = new HashSet <Integer> ();
		HashSet <Integer> NonsynAnnotations = new HashSet <Integer> ();

		HashSet <Integer> foundCodingAnnotations = new HashSet <Integer> ();
		HashSet <Integer> codingAnnotations = new HashSet <Integer> ();

		int varClusterIndex = 0;
		for (Tuple <ArrayList <Integer>, String> vc:variationClustersByLocation){
			foundAnnotations.clear();
			NonsynAnnotations.clear();
			foundNonsynAnnotations.clear();
			codingAnnotations.clear();
			foundCodingAnnotations.clear();

			//for each variation in the cluster associated with cg
			for (Integer varIndex: vc.get_first()){
				if (variationSet.get(varIndex).getVariation().getSynTage() == SNP_TYPE.NON_SYNOUNYMOUS){
					NonsynAnnotations.add(varIndex);
				}
				if (variationSet.get(varIndex).getVariation().getSynTage() == SNP_TYPE.SYNOUNYMOUS || 
						variationSet.get(varIndex).getVariation().getSynTage() == SNP_TYPE.NON_SYNOUNYMOUS ){
					codingAnnotations.add(varIndex);
				}

				for (AnnotationSummary a:variationSet.get(varIndex).getAnnotations()){
					foundAnnotations.add(a.getId());
					annotationIdNameMap.put(a.getId(), a.toString());
					if (variationSet.get(varIndex).getVariation().getSynTage() == SNP_TYPE.NON_SYNOUNYMOUS){
						foundNonsynAnnotations.add(a.getId());
					}
					if (variationSet.get(varIndex).getVariation().getSynTage() == SNP_TYPE.SYNOUNYMOUS || 
							variationSet.get(varIndex).getVariation().getSynTage() == SNP_TYPE.NON_SYNOUNYMOUS){
						foundCodingAnnotations.add(a.getId());
					}
				}
			}
			//LB.debug("found " + foundAnnotations.size()  + " annotation clusters");
			if (foundAnnotations.size() != 0){
				for (int annotId:foundAnnotations){
					if (!variationClustersByAnnotations.containsKey(annotId)){
						variationClustersByAnnotations.put(annotId, new ArrayList <Integer> ());
					}	
					variationClustersByAnnotations.get(annotId).add(varClusterIndex);
				}
			}
			varClusterIndex ++;

			if (foundNonsynAnnotations.size() != 0){
				for (int annotId:foundNonsynAnnotations){
					if (!nonSynVariationClustersByAnnotations.containsKey(annotId)){
						nonSynVariationClustersByAnnotations.put(annotId, new ArrayList <Integer> ());
					}	
					nonSynVariationClustersByAnnotations.get(annotId).addAll(NonsynAnnotations);
				}
			}

			if (foundCodingAnnotations.size() != 0){
				for (int annotId:foundCodingAnnotations){
					if (!codingVariationClustersByAnnotations.containsKey(annotId)){
						codingVariationClustersByAnnotations.put(annotId, new ArrayList <Integer> ());
					}	
					codingVariationClustersByAnnotations.get(annotId).addAll(codingAnnotations);
				}
			}

		}
	}


	private static void writeClusterVariations(String outPutPath){


		for (String cg:cancerGroupNames){
			HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> abuff = 
				new HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> ();
			HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> abuffs = 
				new HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> ();

			//for each cancer group create a directory;		
			String path = outPutPath+"/"+cg;
			Utils.creatDirectory(path);
			HashSet<String> processedRegions = new HashSet <String> ();
			for (int annotId:variationClustersByAnnotations.keySet()){
				//LB.debug(annotationIdNameMap.get(annotId));
				//annotation info format: id:chr|start|end:name:displayId
				String [] ss = annotationIdNameMap.get(annotId).split(":");
				String key = ss[1]+"_"+ss[2];
				String annoType =ss[2];
				/*
				if (ss[2].equals("GENE")){
					key = ss[2] + "_" + ss[3];
				}
				 */
				if (processedRegions.contains(key)){
					continue;
				}

				processedRegions.add(key);

				String libsTotal = "";
				String libsNonUnique = "";
				ArrayList <Integer> clusterIds = new ArrayList <Integer> ();
				for (int varClusterId:variationClustersByAnnotations.get(annotId)){
					if (libsTotal.length() == 0){
						libsTotal = variationClustersByLocation.get(varClusterId).get_second();
					} else {
						libsTotal += "," + variationClustersByLocation.get(varClusterId).get_second();
					}
					HashMap <String, Integer> libCounts = libsInCancerType(variationClustersByLocation.get(varClusterId).get_second(), true);
					if (libCounts.get(cg) != 0){
						clusterIds.add(varClusterId);
					}

					for (int vid:variationClustersByLocation.get(varClusterId).get_first()){

						if (libsNonUnique.length() == 0){
							libsNonUnique = variationSet.get(vid).getVariation().getLibraryIds();
						} else {
							libsNonUnique += "," + 	variationSet.get(vid).getVariation().getLibraryIds();
						}
					}

				}

				if (!abuff.containsKey(annoType)){
					abuff.put(annoType, new ArrayList <Tuple <Integer, StringBuffer>>());
					abuffs.put(annoType, new ArrayList <Tuple <Integer, StringBuffer>>());
				}
				HashMap <String, Integer> libCountTotal = libsInCancerType(libsTotal, true);
				HashMap <String, Integer> libCountTotalNonUnique = libsInCancerType(libsNonUnique, false);
				if (libCountTotal.get(cg) > minClusterLibraries){
					//write the variation in current annotation
					String countString = cg+":"+libCountTotal.get(cg) + "(" + libCountTotalNonUnique.get(cg) + ")";
					for (String ctt:libCountTotal.keySet()){
						if (!ctt.equals(cg)){
							countString += "\t" + ctt+":"+libCountTotal.get(ctt) + "(" + libCountTotalNonUnique.get(ctt) + ")";
						}
					}
					StringBuffer sbf = new StringBuffer();
					StringBuffer sbfs = new StringBuffer();
					sbf.append(annotationIdNameMap.get(annotId) + "\t" + countString+"\n");
					sbfs.append(annotationIdNameMap.get(annotId) + "\t" + countString+"\n");
					for (int id:clusterIds){
						for (int vid:variationClustersByLocation.get(id).get_first()){
							sbf.append("\t"+variationSet.get(vid).getVariation().toString()+"\t" + variationSet.get(vid).getVariation().getComments() + "\n");
						}
						sbf.append("\t\n");
					}

					abuff.get(annoType).add(new Tuple <Integer, StringBuffer> (libCountTotal.get(cg), sbf));
					abuffs.get(annoType).add(new Tuple <Integer, StringBuffer> (libCountTotal.get(cg), sbfs));
				}

			}
			//sorting and writing buffers
			for (String annot:abuff.keySet()){
				Collections.sort(abuff.get(annot), ORDER_BUFFER);
				FileOut fo = new FileOut (LB, path+"/"+annot+".clusters.txt", false);
				for (Tuple <Integer, StringBuffer> t:abuff.get(annot)){
					fo.writeln(t.get_second().toString());						
				}
				fo.close();
				Collections.sort(abuffs.get(annot), ORDER_BUFFER);
				fo = new FileOut (LB, path+"/"+annot+".clusters.summary.txt", false);
				for (Tuple <Integer, StringBuffer> t:abuffs.get(annot)){
					fo.writeln(t.get_second().toString());						
				}
				fo.close();
			}
		}
	}


	private static void writeClusterVariationsByLocation(String outPutPath){


		for (String cg:cancerGroupNames){

			//for each cancer group create a directory;		
			String path = outPutPath+"/"+cg;
			Utils.creatDirectory(path);
			ArrayList <Tuple <Integer, Integer>> sortedClusterByLocation = new ArrayList <Tuple <Integer, Integer>> ();
			int index = 0;
			for (Tuple <ArrayList <Integer>, String> t: variationClustersByLocation){
				HashMap <String, Integer> libCounts = libsInCancerType(t.get_second(), true);
				sortedClusterByLocation.add(new Tuple <Integer, Integer> (index++, libCounts.get(cg)));
			}

			Collections.sort(sortedClusterByLocation, Utils.ORDER_TUPLE_INTEGER_INTEGER_DEC);

			FileOut fo = new FileOut (LB, path+"/by.location.clusters.txt", false);
			FileOut fos = new FileOut (LB, path+"/by.location.clusters.summary.txt", false);

			for (Tuple <Integer, Integer> t:sortedClusterByLocation){
				if (t.get_second() > minClusterLibraries){

					HashMap <String, Integer> libCounts = libsInCancerType(variationClustersByLocation.get(t.get_first()).get_second(), true);
					HashMap <String, Integer> libCountTotalNonUnique = libsInCancerType(variationClustersByLocation.get(t.get_first()).get_second(), false);
					//write the variation in current annotation
					String countString = cg+":"+libCounts.get(cg) + "(" + libCountTotalNonUnique.get(cg) + ")";
					for (String ctt:libCounts.keySet()){
						if (!ctt.equals(cg)){
							countString += "\t" + ctt+":"+libCounts.get(ctt) + "(" + libCountTotalNonUnique.get(ctt) + ")";
						}
					}
					int varCount = 0;
					for (int vid:variationClustersByLocation.get(t.get_first()).get_first()){
						varCount += variationSet.get(vid).getVariation().getLibraryIds().split(",").length;
					}

					fo.writeln(countString + "\t" + variationClustersByLocation.get(t.get_first()).get_second() + "\t" + varCount);
					fos.writeln(countString);
					for (int vid:variationClustersByLocation.get(t.get_first()).get_first()){
						fo.writeln("\t"+variationSet.get(vid).getVariation().toString() + "\t" + variationSet.get(vid).getVariation().getComments() 
								+ "\t" + variationSet.get(vid).annotString());
					}
					fo.writeln("");
				}
			}
		}
	}


	private static void writeCodingClusterVariations(String outPutPath, HashMap <Integer , ArrayList <Integer>> mutationCluster){


		for (String cg:cancerGroupNames){
			HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> abuff = 
				new HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> ();
			HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> abuffs = 
				new HashMap <String, ArrayList <Tuple <Integer, StringBuffer>>> ();

			//for each cancer group create a directory;		
			String path = outPutPath+"/"+cg;
			Utils.creatDirectory(path);
			HashSet<String> processedRegions = new HashSet <String> ();
			for (int annotId:mutationCluster.keySet()){
				//LB.debug(annotationIdNameMap.get(annotId));
				//annotation info format: id:chr|start|end:name:displayId
				String [] ss = annotationIdNameMap.get(annotId).split(":");
				String key = ss[1]+"_"+ss[2];
				String annoType =ss[2];
				/*
				if (ss[2].equals("GENE")){
					key = ss[2] + "_" + ss[3];
				}
				 */
				if (processedRegions.contains(key)){
					continue;
				}

				processedRegions.add(key);

				String libsTotal = "";
				ArrayList <Integer> varIds = new ArrayList <Integer> ();
				for (int varId:mutationCluster.get(annotId)){

					if (libsTotal.length() == 0){
						libsTotal = variationSet.get(varId).getVariation().getLibraryIds();
					} else {
						libsTotal += "," + variationSet.get(varId).getVariation().getLibraryIds();
					}
					HashMap <String, Integer> libCounts = libsInCancerType(variationSet.get(varId).getVariation().getLibraryIds(), true);
					if (libCounts.get(cg) != 0){
						varIds.add(varId);
					}
				}

				if (!abuff.containsKey(annoType)){
					abuff.put(annoType, new ArrayList <Tuple <Integer, StringBuffer>>());
					abuffs.put(annoType, new ArrayList <Tuple <Integer, StringBuffer>>());
				}
				HashMap <String, Integer> libCountTotal = libsInCancerType(libsTotal, true);
				HashMap <String, Integer> libCountTotalNonUnique = libsInCancerType(libsTotal, false);
				if (libCountTotal.get(cg) > minClusterLibraries){
					//write the variation in current annotation
					String countString = cg+":"+libCountTotal.get(cg) + "(" + libCountTotalNonUnique.get(cg) + ")";
					for (String ctt:libCountTotal.keySet()){
						if (!ctt.equals(cg)){
							countString += "\t" + ctt+":"+libCountTotal.get(ctt) + "(" + libCountTotalNonUnique.get(ctt) + ")";
						}
					}
					StringBuffer sbf = new StringBuffer();
					StringBuffer sbfs = new StringBuffer();
					sbf.append(annotationIdNameMap.get(annotId) + "\t" + countString+"\n");
					sbfs.append(annotationIdNameMap.get(annotId) + "\t" + countString+"\n");
					for (int vid:varIds){
						sbf.append("\t"+variationSet.get(vid).getVariation().toString() + "\t" + variationSet.get(vid).getVariation().getComments() + "\t" + variationSet.get(vid).annotString()+"\n");
						sbf.append("\t\n");
					}

					abuff.get(annoType).add(new Tuple <Integer, StringBuffer> (libCountTotal.get(cg), sbf));
					abuffs.get(annoType).add(new Tuple <Integer, StringBuffer> (libCountTotal.get(cg), sbfs));
				}

			}
			//sorting and writing buffers
			for (String annot:abuff.keySet()){
				Collections.sort(abuff.get(annot), ORDER_BUFFER);
				FileOut fo = new FileOut (LB, path+"/"+annot+".clusters.txt", false);
				for (Tuple <Integer, StringBuffer> t:abuff.get(annot)){
					fo.writeln(t.get_second().toString());						
				}
				fo.close();
				Collections.sort(abuffs.get(annot), ORDER_BUFFER);
				fo = new FileOut (LB, path+"/"+annot+".clusters.summary.txt", false);
				for (Tuple <Integer, StringBuffer> t:abuffs.get(annot)){
					fo.writeln(t.get_second().toString());						
				}
				fo.close();
			}
		}
	}

	private static HashMap<String, Integer> libsInCancerType(String libs, boolean useUnique) {
		HashMap <String, Integer> res = new HashMap <String, Integer> ();
		for (String cg:cancerGroupNames){
			res.put(cg, 0);
		}
		HashSet <String> unique = new HashSet <String> ();
		for (String lib:libs.split(",")){
			if (useUnique){
				if (unique.contains(lib)){
					continue;
				}
				unique.add(lib);
			}
			if (libraryCancerGroupMap.containsKey(lib)){
				String cg = libraryCancerGroupMap.get(lib);
				res.put(cg, res.get(cg) + 1);
			}
		}
		return res;
	}

	private static ArrayList<String> req_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_CONF 		[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]); //variation file
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MIN_LIBS	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_ANNOT_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_FORMAT [ParseInput.FIELD_NAME]);
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
			add(ParseInput.PARAM_CANCER_TYPES	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_PROTOCOL	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_LIBRARY_INFO_FILE [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_CANCER_CLASSIFY_FIELD[ParseInput.FIELD_NAME]);		
		}
	};




	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		confFile 	= 					pi.get(ParseInput.PARAM_CONF [ParseInput.FIELD_NAME]);
		variationDatabase = 					pi.get(ParseInput.PARAM_DB_NAME[ParseInput.FIELD_NAME]);
		annotationDatabase = 					pi.get(ParseInput.PARAM_ANNOT_DB_NAME[ParseInput.FIELD_NAME]);
		confFile 	= 					pi.get(ParseInput.PARAM_CONF [ParseInput.FIELD_NAME]);
		output	= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		input   = 					pi.get(ParseInput.PARAM_IN_PATH [ParseInput.FIELD_NAME]);
		cancerType	= 					pi.get(ParseInput.PARAM_CANCER_TYPES [ParseInput.FIELD_NAME]).split(",");
		protocol	= 					pi.get(ParseInput.PARAM_PROTOCOL [ParseInput.FIELD_NAME]);
		format	= 					pi.get(ParseInput.PARAM_FORMAT[ParseInput.FIELD_NAME]);
		ClassifyingField = 					pi.get(ParseInput.PARAM_CANCER_CLASSIFY_FIELD [ParseInput.FIELD_NAME]);
		sampleMapFile = 					pi.get(ParseInput.PARAM_LIBRARY_INFO_FILE[ParseInput.FIELD_NAME]);
		if (sampleMapFile == null){
			if (ClassifyingField == null){
				LB.error("you need to specify a classifying field (eg. tissue)");
				LB.die();				
			}
			if (protocol == null && cancerType == null){
				LB.error("you need to specify either a protocol or a cancer type or both");
				LB.die();
			}
		}
	}

	private static void init(){
		if (sampleMapFile != null){
			loadTargetSamplesFromFile(sampleMapFile);
		} else {
			loadTargetSamples (protocol);
		}		
	}
	private static void clusterVariations() {

		Utils.creatDirectory(output);
		LB.debug("Clustering all chromosomes" );
		loadAllVariationSets(input);
		clusterVariations(output) ;
	}

	private static ArrayList<VariationAnnotationRecord> loadAnnotatedVariations(String fname, String format) {
		ArrayList<VariationAnnotationRecord> res = new ArrayList<VariationAnnotationRecord> ();

		GenericVariationAnnotationItr itr = new GenericVariationAnnotationItr(LB, fname, format);
		int excluded = 0;
		for (VariationAnnotationRecord vr:itr){
			boolean add = true;
			if (excludeAnnotations != null && excludeAnnotations.size() != 0){
				for (AnnotationSummary as:vr.getAnnotations()){
					if (excludeAnnotations.contains(as.getName().toUpperCase())){
						add = false;
						break;
					}
				}
			}
			if (add){
				res.add(vr);
			} else {
				excluded ++;
			}
		}
		LB.debug(res.size() + " annotated variations are read from file " + fname);
		LB.debug("excluded " + excluded + " variations for falling in an excluding annotation class");
		header = itr.getHeader();
		itr.close();

		return res;
	}
	
	/*
	private static ArrayList<VariationAnnotationRecord> loadAnnotatedVariations(String fname, boolean unformatted, int libIndex, int annotIndex) {
		ArrayList<VariationAnnotationRecord> res = new ArrayList<VariationAnnotationRecord> ();

		FileIn fin = new FileIn  (LB, fname, "\t", true);

		LB.debug("reading variations from "  + fname);
		//** 
		 //annotated: 
	 	//#type   chr     id      start   end     obs     ref     synonymous      cancer_count    normal_count    libraryIds      
		//	 id:chr|start|end:name:displayId(optional)
		/ S       10      118960927       51031   51031   G       A       nc      1       0       WT002
		//D       10      8175550 51847   51847   -       -       na      5       3       HS1780,A00042_T,HS1783,A00082_T,A00161_T
		//I       10      8825776 55898   55898   -       -       na      2       2       A00055_T,HS1802

		String [] line = null;
		int filtered = 0;
		int cosmicVariations = 0;
		final int typeIndex = 0;
		final int chrIndex = 1;
		final int idIndex = 2;
		final int startIndex = 3;
		final int endIndex = 4;
		final int altIndex = 5;
		final int refIndex = 6;
		final int synIndex = 7;
		final int cancerCountIndex = 8;
		final int normalCountIndex = 9;
		//final int libIndex = 10;
		//final int annotIndex = 11; //annotation is optional

		while ((line = fin.get_next()) != null ) {
			if (res.size() > 1000){
				//break;
			}
			// ESCA-JAVA0076:
			if (line[0].startsWith("#")) {
				//this variation is not annotated or it is the header
				continue;
			}

			if (line.length < 11){
				LB.error("error in variation file format :" + fname);
				LB.error(Utils.stringArrayToString(line, "\t"));
				LB.die();
			}

			boolean include = false;
			for (String lib :line[libIndex].split(",")){
				if (libraryCancerGroupMap.keySet().contains(lib)){
					include = true;
					break;
				}
			}
			if (!include){
				//if the snp does not occur in any target library then skip it.
				filtered ++;
				continue;
			}
			SNP_TYPE stype = SNP_TYPE.UNKNOWN;
			if (line[synIndex].equals("syn")){
				stype = SNP_TYPE.SYNOUNYMOUS;
			}
			else if (line[synIndex].equals("nsyn")){
				stype = SNP_TYPE.NON_SYNOUNYMOUS;
			}
			else if (line[synIndex].equals("nc")){
				stype = SNP_TYPE.NON_CODING;
			}
			else {
				stype = SNP_TYPE.UNKNOWN;
			}
			char alt = ' ';
			char ref = ' ';
			if (line[altIndex].length() != 0){
				alt = line[altIndex].charAt(0);
			}
			if (line[refIndex].length() != 0){
				ref = line[refIndex].charAt(0);
			}
			int cancer = -1;
			int normal = -1;
			if (!unformatted){
				cancer = Integer.valueOf(line[cancerCountIndex]);
				normal = Integer.valueOf(line[normalCountIndex]);

				if (normal > 0.2*cancer){
					continue;
				}
			}

			String tail = null;

			if (unformatted){
				for (int i = 7; i < annotIndex; i++){
					if (tail == null){
						tail = line[i];
					} else {
						tail += "\t" + line[i];
					}
				}
			}
			VariationRecord v = new VariationRecord(line[typeIndex].charAt(0), line[chrIndex], Integer.valueOf(line[idIndex]), 
					Integer.valueOf(line[startIndex]), Integer.valueOf(line[endIndex]), alt,
					ref, line[libIndex], stype, 
					cancer, normal, tail);
			ArrayList <AnnotationSummary> annList = new ArrayList <AnnotationSummary> ();
			boolean filterVariation = false;
			for (int k=annotIndex; k<line.length; k++) {
				 //* due to an error in writing the variations file an extra \t was inserted between the 
				 //* variation and annotation record.
				 //* Thus, if (line[k].length() < 1) we ignore the current record. 
				 //


				if (line[k].length() < 1) {
					continue;
				}

				//id + ":" + chr +"|" + start + "|" + end + ":" + name + ":" + displayId
				String [] anItem = line[k].split(":");
				int id = Integer.valueOf(anItem[0]);
				String [] range = anItem[1].split("\\|");
				String chr = range[0];
				int start = Integer.valueOf(range[1]);
				int end = Integer.valueOf(range[2]);
				String name = anItem[2];
				String displayId = "";
				 //some displayId's contain ':'

				for (int j=3;j<anItem.length;j++) {
					if (displayId.length() == 0) {
						displayId = anItem[j];
					} else {
						displayId += ":" + anItem[j];
					}
				}
				if (name.equals("VARIATION") && !displayId.contains("Whole gene deletion")) {
					 //* Excluding known cancer variations (i.e. the COSMIC variations)
					 //* except the "whole gene deletion" event in which the whole gene is deleted. 
					cosmicVariations ++;
					//filterVariation = true;
					//break;
				}
				if (filterVariation) {
					break;
				}

				annList.add(new AnnotationSummary (id, chr, start, end, name, displayId));

			}
			if (!filterVariation) {
				res.add(new VariationAnnotationRecord(v, annList));
			} else {
				filtered ++;
			}
		}

		LB.debug(res.size() + " variations are read");
		LB.debug(filtered + " variations were filtered");
		LB.debug(cosmicVariations + " cosmic variations found");
		return res;
	}*/

	public static void main(String [] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Finding Common Somatic Variations", "$Revision: 2.0 $");
		HashMap<String, String> Variables = null;
		try {
			Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		parse_input(Variables);		//interprets command line args.
		assert(Variables != null);

		Ensembl.init(LB, "human", confFile, "A");
		psqlu = new PSQLutils(LB, psqlFile, variationDatabase);
		VariationDButils.init(LB, psqlu);

		psqluAnnDB = new PSQLutils(LB, psqlFile, annotationDatabase);
		AnnotationDButils.init(LB, psqluAnnDB);
		excludeAnnotations = new HashSet <String> ();
		//excludeAnnotations.add("SHM_TARGET");
		init();
		double maxPvalue = 0.001;
		int minVarPerCluster = 5;
		int minLibsPerCluster = 4;

		clusterVariations();
		//Utils.creatDirectory(output + "/annotation_free_cluster");
		//clusterAllVariation(input, output + "/annotation_free_cluster", maxPvalue, minVarPerCluster, minLibsPerCluster);
		psqlu.close();
		LB.close();
	}

}

