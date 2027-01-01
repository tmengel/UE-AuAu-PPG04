#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent19()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9014,227.8704,3638.441);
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
   
   Double_t g_nwindows_cent19_fx1100[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent19_fy1100[8] = { 1528.32, 1451.52, 2634.211, 2250.144, 1820.031, 1389.946, 1021.26, 360.8993 };
   Double_t g_nwindows_cent19_fex1100[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent19_fey1100[8] = { 0, 0, 0.004518563, 0.0136961, 0.01928322, 0.0221611, 0.02714607, 0.01031981 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent19_fx1100,g_nwindows_cent19_fy1100,g_nwindows_cent19_fex1100,g_nwindows_cent19_fey1100);
   gre->SetName("g_nwindows_cent19");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent191100 = new TH1F("Graph_g_nwindows_cent191100","Graph",100,0,185.8);
   Graph_g_nwindows_cent191100->SetMinimum(1);
   Graph_g_nwindows_cent191100->SetMaximum(3424.474);
   Graph_g_nwindows_cent191100->SetDirectory(nullptr);
   Graph_g_nwindows_cent191100->SetStats(0);
   Graph_g_nwindows_cent191100->SetLineWidth(2);
   Graph_g_nwindows_cent191100->SetMarkerStyle(20);
   Graph_g_nwindows_cent191100->SetMarkerSize(1.2);
   Graph_g_nwindows_cent191100->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent191100->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent191100->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent191100->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent191100->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent191100->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent191100->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent191100->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent191100->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent191100->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent191100->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent191100->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent191100->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent191100->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent191100->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent191100->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent191100->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent191100->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent191100->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent191100->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent191100);
   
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
      tex = new TLatex(0.55,0.75,"38-40%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
