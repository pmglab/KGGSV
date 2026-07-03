package edu.sysu.pmglab.sdfa;

import edu.sysu.pmglab.sdfa.sdf.conversion.type.*;

/**
 * @author Wenjie Peng
 * @create 2025-07-18 04:14
 * @description
 */
public class SDFReaderOption {
    IIDConversion IDConversion;
    IREFConversion REFConversion;
    IALTConversion ALTConversion;
    IQUALConversion QUALConversion;
    IINFOConversion INFOConversion;
    IFILTERConversion FILTERConversion;
    IGTMetricsConversion GTMetricsConversion;

    public static SDFReaderOption instance(SDFHeader header) {
        return new SDFReaderOption(header);
    }

    public SDFReaderOption(SDFHeader header) {
        IDConversion = new IIDConversion.DefaultIDConversion();
        REFConversion = new IREFConversion.DefaultREFConversion();
        ALTConversion = new IALTConversion.DefaultALTConversion();
        QUALConversion = new IQUALConversion.DefaultQUALConversion();
        INFOConversion = new IINFOConversion(header.getLocalINFOKeySet());
        FILTERConversion = new IFILTERConversion.DefaultFilterConversion();
        GTMetricsConversion = new IGTMetricsConversion.DefaultGTMetricsConversion();
    }

    public IIDConversion getIDConversion() {
        return IDConversion;
    }

    public SDFReaderOption setIDConversion(IIDConversion IDConversion) {
        this.IDConversion = IDConversion;
        return this;
    }

    public IREFConversion getREFConversion() {
        return REFConversion;
    }

    public SDFReaderOption setREFConversion(IREFConversion REFConversion) {
        this.REFConversion = REFConversion;
        return this;
    }

    public IALTConversion getALTConversion() {
        return ALTConversion;
    }

    public SDFReaderOption setALTConversion(IALTConversion ALTConversion) {
        this.ALTConversion = ALTConversion;
        return this;
    }

    public IQUALConversion getQUALConversion() {
        return QUALConversion;
    }

    public SDFReaderOption setQUALConversion(IQUALConversion QUALConversion) {
        this.QUALConversion = QUALConversion;
        return this;
    }

    public IINFOConversion getINFOConversion() {
        return INFOConversion;
    }

    public SDFReaderOption setINFOConversion(IINFOConversion INFOConversion) {
        this.INFOConversion = INFOConversion;
        return this;
    }

    public IFILTERConversion getFILTERConversion() {
        return FILTERConversion;
    }

    public SDFReaderOption setFILTERConversion(IFILTERConversion FILTERConversion) {
        this.FILTERConversion = FILTERConversion;
        return this;
    }

    public IGTMetricsConversion getGTMetricsConversion() {
        return GTMetricsConversion;
    }

    public SDFReaderOption setGTMetricsConversion(IGTMetricsConversion GTMetricsConversion) {
        this.GTMetricsConversion = GTMetricsConversion;
        return this;
    }

}
