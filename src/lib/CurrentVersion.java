package src.lib;

import src.lib.ioInterfaces.Log_Buffer;

/**
 * This class does nothing but announce the current version of the package. It
 * is updated once before a tag (eg VER = "4.0.15"), and once after a tag. (eg.
 * VER = "4.0.16-dev")
 * 
 * @author afejes
 * @version $Revision: 3324 $ 
 */
// ESCA-JAVA0014:
public class CurrentVersion {

	
	private static final String VER = "4.0.17-dev";
	
	public static final String get_version() {
		return VER;
	}
	
	public CurrentVersion(final Log_Buffer LB) {
		LB.package_announce("Vancouver Short Read Analysis Package                " + VER); 
	}
	
	
}
