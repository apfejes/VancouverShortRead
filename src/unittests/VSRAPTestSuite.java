package src.unittests;

import junit.framework.Test;
import junit.framework.TestSuite;

/**
 * Scaffolding for a test suite for VSRAP - not yet implemented.
 * @author afejes
 * @version $Revision$
 */
public class VSRAPTestSuite {
	
	private VSRAPTestSuite() {}
	
    public static Test suite() {

        TestSuite suite = new TestSuite();
  
        //
        // The ShoppingCartTest we created above.
        //
        suite.addTestSuite(Test_maq_iterator.class);
        //suite.addTestSuite(testClass);
        
        
        //
        // Another example test suite of tests.
        // 
        
        //suite.addTest(CreditCardTestSuite.suite());

        //
        // Add more tests here
        //

        return suite;
    }

    /**
     * Runs the test suite using the textual runner.
     * @param args
     */
    public static void main(String[] args) {
        junit.textui.TestRunner.run(suite());
        
        
    }
}
