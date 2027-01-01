#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent27()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.906,227.8704,3638.467);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_nwindows_cent27_fx1108[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent27_fy1108[8] = { 1528.32, 1451.519, 2634.229, 2250.209, 1820.12, 1390.04, 1021.386, 360.9412 };
   Double_t g_nwindows_cent27_fex1108[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent27_fey1108[8] = { 0, 0.0006958249, 0.002868164, 0.007555954, 0.01059525, 0.01170282, 0.0142049, 0.005521621 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent27_fx1108,g_nwindows_cent27_fy1108,g_nwindows_cent27_fex1108,g_nwindows_cent27_fey1108);
   gre->SetName("g_nwindows_cent27");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent271108 = new TH1F("Graph_g_nwindows_cent271108","Graph",100,0,185.8);
   Graph_g_nwindows_cent271108->SetMinimum(1);
   Graph_g_nwindows_cent271108->SetMaximum(3424.498);
   Graph_g_nwindows_cent271108->SetDirectory(nullptr);
   Graph_g_nwindows_cent271108->SetStats(0);
   Graph_g_nwindows_cent271108->SetLineWidth(2);
   Graph_g_nwindows_cent271108->SetMarkerStyle(20);
   Graph_g_nwindows_cent271108->SetMarkerSize(1.2);
   Graph_g_nwindows_cent271108->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent271108->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent271108->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent271108->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent271108->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent271108->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent271108->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent271108->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent271108->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent271108->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent271108->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent271108->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent271108->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent271108->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent271108->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent271108->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent271108->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent271108->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent271108->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent271108->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent271108);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.55,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.75,"54-56%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
