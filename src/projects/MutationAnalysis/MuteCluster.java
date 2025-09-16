package src.projects.MutationAnalysis;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.ParseInput;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.MutationAnalysis.Iterators.GenericVariationAnnotationItr;
import src.projects.MutationAnalysis.Utils.AnnotationDButils;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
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

public class MuteCluster {


	//	private static final double P_VALUE_THRESHOLD = -5;
	private static final int MAX_VARIATION_DIST_IN_CLUSTER = 1;
	private static String output;
	private static String input;
	private static String psqlFile;
	private static String variationDatabase;
	private static String annotationDatabase;
	private static String sampleMapFile;
	private static String format;
	private static int minVarPerCluster;
	private static int minLibsPerCluster;
	private static int maxDistForAdjMutationInCluster;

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
	private static PSQLutils psqluAnnDB;
	//private static boolean unformattedInput = true; //when the input variation format does not follow the standard, in this case the first 7 field indicate the position of the variation and the rest of the columns are added as comment.
	private MuteCluster(){}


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
			//tag(ids/type)	group_name   cancer/normal	lib1,lib2,...(type1,type2,...)

			if (line[0].startsWith("#")){
				continue;
			}
			if (line.length < 4){
				LB.error("expecting three fields in each line in sample file names");
				LB.die();
			}
			if (cancerGroupLibrariesMap.containsKey(line[1])){
				LB.error("The group Id has to be unique. " + line[1] + " is repeated");
				LB.die();
			}
			cancerGroupNames.add(line[1]);
			if (line[0].equals("ids")){
				HashSet <String> libNames = new HashSet <String> ();
				for (String l:line[3].split(",")){
					libNames.add(l);
					libraryCancerGroupMap.put(l, line[1]);
				}
				cancerGroupLibrariesMap.put(line[1], libNames);
			} else if (line[0].equals("type")){
				//type => tissue:type:sub_type:location:protocol eg. blood:lymphoma:dlbcl:lymph:genome
				HashSet <String> libNames = getLibrariesByType (line[2].toLowerCase().equals("cancer") || line[2].toLowerCase().equals("tumor"), line[3]);
				cancerGroupLibrariesMap.put(line[1], libNames);
				for (String l:libNames){
					libraryCancerGroupMap.put(l, line[1]);
				}
			} else {
				LB.error("expecting ids or type in the first field in sample file names");
				LB.die();
			}
		}
		for (String k:cancerGroupLibrariesMap.keySet()){
			LB.debug(k+":" + cancerGroupLibrariesMap.get(k).size());
			LB.debug("\t" + Utils.stringArrayToString(cancerGroupLibrariesMap.get(k), ","));
		}
		in.close();
	}


	private static HashSet<String> getLibrariesByType(boolean cancer, String typeStr) {

		String [] ss = typeStr.split(":", -1);
		//tissue:type:sub_type:location:protocol eg. blood:lymphoma:dlbcl:lymph:genome
		String tissue = ss[0];
		String type = ss[1];
		String subType = ss[2];
		String location = ss[3];
		String protocol = ss[4];

		HashSet <String> targetLibs = new HashSet <String> ();
		String q = "SELECT name FROM " + libraryTable + " as l, "  + sampleTable +  
			" as s WHERE l.cancer=" + cancer + " AND l.sample_id = s.sample_id";
		boolean typeSepcified = false;
		if (tissue.length() != 0 ){
			q += " AND tissue = '" + tissue + "'";
			typeSepcified = true;
		}
		if (type.length() != 0 ){
			q += " AND type = '" + type + "'";
			typeSepcified = true;
		}
		if (subType.length() != 0 ){
			q += " AND sub_type = '" + subType + "'";
			typeSepcified = true;
		}
		if (location.length() != 0 ){
			q += " AND location = '" + location + "'";
			typeSepcified = true;
		}
		if (!typeSepcified){
			q = "SELECT name FROM " + libraryTable + " as l WHERE l.cancer=" + cancer;
		}
		if (protocol != null && protocol.length() != 0){
			q += " AND l.protocol  = '"+ protocol +"'";
		} 

		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			String lib = PSQLutils.get_field_String(rs, "name");
			targetLibs.add(lib);
		}
		PSQLutils.close_resultset(rs);
		return targetLibs;
	}


	/**
	 * loading variations in all chromosomes at once.
	 * @param path
	 */
	private static void loadAllVariationSets(String path){
		for (String varFile: Utils.getFilesInDir(path)) {
			LB.debug("loading variations in " + varFile);
			if (variationSet == null){
				variationSet = new ArrayList <VariationAnnotationRecord>();
			}
			variationSet.addAll(loadAnnotatedVariations(path + "/" + varFile, format));
		}
		Collections.sort(variationSet);
	}

	/**
	 * Cluster variations by location
	 * 
	 * @param output
	 * @param minVarPerCluster
	 * @param minLibsPerCluster
	 * @param maxDistForAdjMutationInCluster
	 */
	private static void clusterByLocation(String output, int minVarPerCluster, int minLibsPerCluster, int maxDistForAdjMutationInCluster){
		HashMap <String,FileOut> out = new HashMap <String, FileOut> ();
		HashMap <String,FileOut> outSummary = new HashMap <String, FileOut> ();
		for (String cancerType:cancerGroupNames){
			outSummary.put(cancerType, new FileOut (LB, output + "/" + cancerType + ".summary", false));
			out.put(cancerType, new FileOut (LB, output + "/" + cancerType, false));

		}
		int clusterNum = 0;
		for (String cancerType:cancerGroupNames){
			for (int i=0; i<variationSet.size(); i++){
				int j = i+1;
				HashSet <String> libs = new HashSet <String> ();
				HashSet <String> curLibs = new HashSet <String> ();
				for (String l:variationSet.get(i).getVariation().getLibraryIds().split(",")){
					if (cancerGroupLibrariesMap.get(cancerType).contains(l)){
						curLibs.add(l);
					}
				}
				if (curLibs.size() == 0){
					continue;
				}
				libs.addAll(curLibs);
				for (;j<variationSet.size();j++){
					curLibs.clear();
					for (String l:variationSet.get(j).getVariation().getLibraryIds().split(",")){
						if (cancerGroupLibrariesMap.get(cancerType).contains(l)){
							curLibs.add(l);
						}
					}
					if (curLibs.size() == 0){
						continue;
					}
					if(!variationSet.get(j).getVariation().getChr().equals(variationSet.get(j-1).getVariation().getChr())){
						break;
					}
					if(variationSet.get(j).getVariation().getStart() - variationSet.get(j-1).getVariation().getStart() > maxDistForAdjMutationInCluster){
						break;
					}
					libs.addAll(curLibs);
				}
				j --;
				if (j - i + 1 > minVarPerCluster && libs.size() > minLibsPerCluster){
					clusterNum ++;
					String header = "NA:" + variationSet.get(i).getVariation().getChr() + "|" + variationSet.get(i).getVariation().getStart() + 
					"|" + variationSet.get(j).getVariation().getEnd() + ":unannotated:cluster_" + clusterNum + "\t" + cancerType + ":" + libs.size() + "(" + (j - i + 1) + ")\t" + 
					Utils.stringArrayToString(libs, ",");

					outSummary.get(cancerType).writeln(header);
					out.get(cancerType).writeln(header);

					for (int k=i; k<=j; k ++){
						out.get(cancerType).writeln("\t" + variationSet.get(k).getVariation().toString());
					}
					i = j + 1;
				} 			
			}
		}
		for (String cancerType:cancerGroupNames){
			out.get(cancerType).close();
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
		writeClusterVariations(out);
		Utils.creatDirectory(out + "/NON_SYNONYMOUS");
		writeCodingClusterVariations(out + "/NON_SYNONYMOUS", nonSynVariationClustersByAnnotations);

		Utils.creatDirectory(out + "/CODING");
		writeCodingClusterVariations(out + "/CODING", codingVariationClustersByAnnotations);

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
				if (libCountTotal.get(cg) > minLibsPerCluster){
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
							sbf.append("\t"+variationSet.get(vid).getVariation().toString()+ "\n");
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
				fo.writeln("#\t" + VariationRecord.header());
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
				if (libCountTotal.get(cg) > minLibsPerCluster){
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
						sbf.append("\t"+variationSet.get(vid).getVariation().toString() + "\t" + variationSet.get(vid).annotString()+"\n");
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
				fo.writeln("#\t" + VariationRecord.header() + "\t" + AnnotationSummary.header());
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
			add(ParseInput.PARAM_IN_PATH	[ParseInput.FIELD_NAME]); //variation file
			add(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_ANNOT_DB_NAME [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_FORMAT [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_LIBRARY_INFO_FILE [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MIN_LIBS [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MIN_VARIATION [ParseInput.FIELD_NAME]);
			add(ParseInput.PARAM_MAX_VAR_DIST [ParseInput.FIELD_NAME]);
		}
	};

	private static ArrayList<String> opt_param = new ArrayList<String>() {
		private static final long serialVersionUID = 1L;
		{
		}
	};

	private static void parse_input(HashMap<String, String> Variables) {
		ParseInput pi = new ParseInput(LB, req_param, opt_param);
		pi.parse_input(Variables);
		psqlFile 	= 					pi.get(ParseInput.PARAM_PSQL		[ParseInput.FIELD_NAME]);
		variationDatabase  = 					pi.get(ParseInput.PARAM_DB_NAME[ParseInput.FIELD_NAME]);
		annotationDatabase = 					pi.get(ParseInput.PARAM_ANNOT_DB_NAME[ParseInput.FIELD_NAME]);
		output		= 					pi.get(ParseInput.PARAM_OUT_PATH	[ParseInput.FIELD_NAME]); 
		input   	= 					pi.get(ParseInput.PARAM_IN_PATH [ParseInput.FIELD_NAME]);
		format	= 					pi.get(ParseInput.PARAM_FORMAT[ParseInput.FIELD_NAME]);
		sampleMapFile = 					pi.get(ParseInput.PARAM_LIBRARY_INFO_FILE[ParseInput.FIELD_NAME]);
		minLibsPerCluster = 					Integer.valueOf(pi.get(ParseInput.PARAM_MIN_LIBS[ParseInput.FIELD_NAME]));
		minVarPerCluster  = 					Integer.valueOf(pi.get(ParseInput.PARAM_MIN_VARIATION[ParseInput.FIELD_NAME]));
		maxDistForAdjMutationInCluster = 					Integer.valueOf(pi.get(ParseInput.PARAM_MAX_VAR_DIST[ParseInput.FIELD_NAME]));
	}

	private static void init(){
		loadTargetSamplesFromFile(sampleMapFile);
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
		for (VariationAnnotationRecord vr:itr){
			res.add(vr);
		}
		LB.debug(res.size() + " annotated variations are read from file " + fname);
		itr.getHeader();
		itr.close();
		return res;
	}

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

		psqlu = new PSQLutils(LB, psqlFile, variationDatabase);
		VariationDButils.init(LB, psqlu);
		psqluAnnDB = new PSQLutils(LB, psqlFile, annotationDatabase);
		AnnotationDButils.init(LB, psqluAnnDB);
		init();
		clusterVariations();
		Utils.creatDirectory(output + "/annotation_free_cluster");
		clusterByLocation(output + "/annotation_free_cluster", minVarPerCluster, minLibsPerCluster, maxDistForAdjMutationInCluster);
		psqlu.close();
		LB.close();
	}

}

