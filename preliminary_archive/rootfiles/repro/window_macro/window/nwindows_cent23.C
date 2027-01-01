#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent23()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9042,227.8704,3638.457);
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
   
   Double_t g_nwindows_cent23_fx1104[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent23_fy1104[8] = { 1528.32, 1451.52, 2634.222, 2250.186, 1820.08, 1389.988, 1021.316, 360.9104 };
   Double_t g_nwindows_cent23_fex1104[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent23_fey1104[8] = { 0, 0, 0.003493048, 0.01084543, 0.01694151, 0.02200717, 0.02865556, 0.01349593 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent23_fx1104,g_nwindows_cent23_fy1104,g_nwindows_cent23_fex1104,g_nwindows_cent23_fey1104);
   gre->SetName("g_nwindows_cent23");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent231104 = new TH1F("Graph_g_nwindows_cent231104","Graph",100,0,185.8);
   Graph_g_nwindows_cent231104->SetMinimum(1);
   Graph_g_nwindows_cent231104->SetMaximum(3424.489);
   Graph_g_nwindows_cent231104->SetDirectory(nullptr);
   Graph_g_nwindows_cent231104->SetStats(0);
   Graph_g_nwindows_cent231104->SetLineWidth(2);
   Graph_g_nwindows_cent231104->SetMarkerStyle(20);
   Graph_g_nwindows_cent231104->SetMarkerSize(1.2);
   Graph_g_nwindows_cent231104->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent231104->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent231104->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent231104->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent231104->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent231104->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent231104->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent231104->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent231104->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent231104->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent231104->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent231104->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent231104->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent231104->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent231104->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent231104->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent231104->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent231104->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent231104->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent231104->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent231104);
   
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
      tex = new TLatex(0.55,0.75,"46-48%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
