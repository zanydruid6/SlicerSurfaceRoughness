import csv, logging, os
import numpy as np

def laplacian_smooth(vertices, faces, iterations=8):
    """Neighbour-average smoothing, same idea as thesis MATLAB app: Vs = L*V repeated.
    L is row-normalised mesh adjacency. Vertices in mm."""
    v=np.asarray(vertices,dtype=float); f=np.asarray(faces,dtype=int)
    n=len(v); neigh=[set() for _ in range(n)]
    for a,b,c in f:
        neigh[a].update((b,c)); neigh[b].update((a,c)); neigh[c].update((a,b))
    idx=[np.array(sorted(s),dtype=int) if s else np.array([i]) for i,s in enumerate(neigh)]
    vs=v.copy()
    for _ in range(int(iterations)):
        vs=np.array([vs[i].mean(axis=0) for i in idx])
    return vs

def roughness_metrics(vertices, faces, iterations=8):
    """r_um = |V-Vs|*1000 (mm to um). Ra/Rq area-weighted over faces,
    face roughness = mean of its 3 vertex values. Matches MATLAB calcMetrics.
    Also Rp,Rv,Rt,Rmax,Rsk,Rku, areas, volume, SV, R. Research use only."""
    v=np.asarray(vertices,dtype=float); f=np.asarray(faces,dtype=int)
    if len(v)<4 or len(f)<4: raise ValueError("Mesh too small: need at least 4 vertices and 4 faces")
    vs=laplacian_smooth(v,f,iterations)
    r=np.linalg.norm(v-vs,axis=1)*1000.0
    e1=v[f[:,1]]-v[f[:,0]]; e2=v[f[:,2]]-v[f[:,0]]
    cx=np.cross(e1,e2); fa=0.5*np.linalg.norm(cx,axis=1)
    e1s=vs[f[:,1]]-vs[f[:,0]]; e2s=vs[f[:,2]]-vs[f[:,0]]
    fas=0.5*np.linalg.norm(np.cross(e1s,e2s),axis=1)
    Ao=float(fa.sum()); As=float(fas.sum()); At=max(Ao,1e-12)
    rf=r[f].mean(axis=1)
    Ra=float((fa*rf).sum()/At); Rq=float(np.sqrt((fa*rf**2).sum()/At))
    Rp=float(rf.max()); Rv=float(rf.min()); Rt=Rp+abs(Rv)
    mu=float(r.mean()); sg=float(r.std())
    vol=float(abs(np.einsum('ij,ij->i',v[f[:,0]],cx).sum()/6.0))
    return dict(Ra_um=Ra,Rq_um=Rq,Rp_um=Rp,Rv_um=Rv,Rt_um=Rt,Rmax_um=Rt,
      Rsk=float(((r-mu)**3).mean()/max(sg**3,1e-12)),
      Rku=float(((r-mu)**4).mean()/max(sg**4,1e-12)),
      area_mm2=Ao,smooth_area_mm2=As,volume_mm3=vol,
      SV_per_mm=Ao/max(vol,1e-12),area_ratio_R=(Ao-As)/max(As,1e-12),
      vertex_count=int(len(v)),face_count=int(len(f)),iterations=int(iterations),
      roughness_um=r,smoothed_vertices=vs)

try:
    import slicer, qt, vtk
    from slicer.ScriptedLoadableModule import *
    from slicer.util import VTKObservationMixin
    import slicer.util as su
except Exception:
    slicer=None

if slicer:
    class SurfaceRoughness(ScriptedLoadableModule):
        def __init__(self,parent):
            ScriptedLoadableModule.__init__(self,parent)
            self.parent.title="Surface Roughness"
            self.parent.categories=["Quantification"]
            self.parent.dependencies=[]
            self.parent.contributors=["Hafizur Rahman Chowdhury"]
            self.parent.helpText="Compute Ra and Rq surface roughness from a segmentation or model mesh. Research use only, not for clinical use."
            self.parent.acknowledgementText="Based on the author pancreatic duct micro-CT thesis MATLAB tool."
    class SurfaceRoughnessWidget(ScriptedLoadableModuleWidget,VTKObservationMixin):
        def setup(self):
            ScriptedLoadableModuleWidget.setup(self); VTKObservationMixin.__init__(self)
            self.logic=SurfaceRoughnessLogic(); self.metrics=None; self.node=None
            lay=qt.QVBoxLayout(self.parent)
            lay.addWidget(qt.QLabel("Input segmentation or model:"))
            self.selector=slicer.qMRMLNodeComboBox()
            self.selector.nodeTypes=["vtkMRMLSegmentationNode","vtkMRMLModelNode"]
            self.selector.selectNodeUponCreation=True; self.selector.addEnabled=False
            self.selector.removeEnabled=False; self.selector.setMRMLScene(slicer.mrmlScene)
            lay.addWidget(self.selector)
            row=qt.QHBoxLayout(); row.addWidget(qt.QLabel("Smoothing iterations:"))
            self.spin=qt.QSpinBox(); self.spin.minimum=1; self.spin.maximum=30; self.spin.value=8
            row.addWidget(self.spin); lay.addLayout(row)
            self.applyBtn=qt.QPushButton("Compute roughness"); lay.addWidget(self.applyBtn)
            self.exportBtn=qt.QPushButton("Export CSV"); self.exportBtn.enabled=False; lay.addWidget(self.exportBtn)
            self.result=qt.QLabel("Select a node, then compute. Research use only.")
            self.result.wordWrap=True; lay.addWidget(self.result); lay.addStretch(1)
            self.applyBtn.connect("clicked(bool)",self.onApply)
            self.exportBtn.connect("clicked(bool)",self.onExport)
        def onApply(self):
            node=self.selector.currentNode()
            if not node: self.result.text="No input node selected."; return
            try:
                self.metrics=self.logic.run(node,self.spin.value); self.node=node
                m=self.metrics
                self.result.text=(f"Ra {m['Ra_um']:.3f} um, Rq {m['Rq_um']:.3f} um, "
                  f"Rmax {m['Rmax_um']:.3f} um, vertices {m['vertex_count']}, faces {m['face_count']}. "
                  "Heatmap scalar Roughness_um added to model.")
                self.exportBtn.enabled=True
            except Exception as e:
                logging.exception(e); self.result.text=f"Failed: {e}"
        def onExport(self):
            if not self.metrics: return
            path=qt.QFileDialog.getSaveFileName(self.parent,"Export CSV","","CSV (*.csv)")
            if isinstance(path,tuple): path=path[0]
            if path: self.logic.exportCsv(path,self.metrics,self.node.GetName() if self.node else "")
    class SurfaceRoughnessLogic(ScriptedLoadableModuleLogic):
        def polyDataFromNode(self,node):
            if node.IsA("vtkMRMLModelNode"): return node.GetPolyData()
            # Segmentation: export closed surface representation to a model node
            seg=node.GetSegmentation()
            if not seg.GetRepresentation("Closed surface"):
                node.CreateClosedSurfaceRepresentation()
            model=slicer.mrmlScene.AddNewNodeByClass("vtkMRMLModelNode",node.GetName()+"_SurfaceRoughnessModel")
            slicer.modules.segmentations.logic().ExportAllSegmentsToModels(node,model)
            # ExportAllSegmentsToModels may create child models; use first with polydata
            pd=model.GetPolyData()
            if pd and pd.GetNumberOfPoints()>0: return pd
            for i in range(slicer.mrmlScene.GetNumberOfNodesByClass("vtkMRMLModelNode")):
                cand=slicer.mrmlScene.GetNthNodeByClass(i,"vtkMRMLModelNode")
                if cand.GetPolyData() and cand.GetPolyData().GetNumberOfPoints()>0:
                    return cand.GetPolyData()
            raise ValueError("Could not get closed surface mesh from segmentation")
        def run(self,node,iterations=8):
            pd=self.polyDataFromNode(node)
            pts=su.arrayFromVTKMatrix if False else None
            v=np.array([pd.GetPoint(i) for i in range(pd.GetNumberOfPoints())],dtype=float)
            faces=[]
            polys=pd.GetPolys(); polys.InitTraversal(); ids=vtk.vtkIdList()
            while polys.GetNextCell(ids):
                if ids.GetNumberOfIds()==3:
                    faces.append([ids.GetId(0),ids.GetId(1),ids.GetId(2)])
                elif ids.GetNumberOfIds()>3:
                    for k in range(1,ids.GetNumberOfIds()-1):
                        faces.append([ids.GetId(0),ids.GetId(k),ids.GetId(k+1)])
            metrics=roughness_metrics(v,np.array(faces),iterations)
            # Heatmap scalar on a copy model node
            out=slicer.mrmlScene.AddNewNodeByClass("vtkMRMLModelNode",node.GetName()+"_RoughnessHeatmap")
            copy=vtk.vtkPolyData(); copy.DeepCopy(pd)
            arr=vtk.vtkDoubleArray(); arr.SetName("Roughness_um"); arr.SetNumberOfComponents(1)
            for val in metrics["roughness_um"]: arr.InsertNextValue(float(val))
            copy.GetPointData().SetScalars(arr); out.SetAndObservePolyData(copy)
            out.CreateDefaultDisplayNodes()
            dn=out.GetDisplayNode(); dn.SetScalarVisibility(True); dn.SetActiveScalarName("Roughness_um")
            try: dn.SetScalarRange(0,25)
            except Exception: pass
            return metrics
        def exportCsv(self,path,metrics,label=""):
            keys=[k for k in metrics if k not in ("roughness_um","smoothed_vertices")]
            with open(path,"w",newline="") as fh:
                wr=csv.writer(fh); wr.writerow(["label"]+keys)
                wr.writerow([label]+[metrics[k] for k in keys])
    class SurfaceRoughnessTest(ScriptedLoadableModuleTest):
        def runTest(self):
            self.setUp(); self.test_metrics()
        def test_metrics(self):
            v=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[1,1,1]],float)
            f=np.array([[0,1,2],[0,1,3],[0,2,3],[1,2,4],[2,3,4]])
            m=roughness_metrics(v,f,2); assert m["Ra_um"]>=0 and m["Rq_um"]>=m["Ra_um"]*0.5
            self.delayDisplay("SurfaceRoughness test passed")
