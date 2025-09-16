package src.projects.MutationAnalysis.Iterators;

import java.util.Iterator;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.objects.VariationRecord;

public class GenericVariationRecordItr implements VariationItrInterface{

	private String file;
	private String format;
	private static Log_Buffer LB;
	private VariationItrInterface itr;
	public GenericVariationRecordItr(Log_Buffer LB, String file, String format){
		this.file = file;
		this.format = format;
		GenericVariationRecordItr.LB = LB;
	}

	@SuppressWarnings("unchecked")
	public Iterator<VariationRecord> iterator() {
		if (format.equals("snp-basic")){
			itr = new BasicSNPVariationRecordItr(LB, file);
		} else if (format.equals("snp-germline")){
			itr = new GermlineSNPVariationRecordItr(LB, file);
		} else if (format.equals("somatic")){
			itr = new SomaticSNPVariationRecordItr(LB, file);
		} else if (format.equals("rare")){
			itr = new RareSNPVariationRecordItr(LB, file);
		} else {
			LB.error("invalid format for variation file " + format);
			LB.die();
		}
		return (Iterator<VariationRecord>) itr;
	}
	
	public void close(){
		itr.close();
	}

	@Override
	public String getHeader() {
		return itr.getHeader();
	}

	@Override
	public boolean hasNext() {
		// TODO Auto-generated method stub
		return itr.hasNext();
	}

	@Override
	public VariationRecord next() {
		// TODO Auto-generated method stub
		return itr.next();
	}
}
