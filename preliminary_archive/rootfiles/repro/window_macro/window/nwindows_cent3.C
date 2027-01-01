#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent3()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.7899,227.8704,3637.809);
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
   
   Double_t g_nwindows_cent3_fx1084[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent3_fy1084[8] = { 1528.32, 1451.51, 2633.753, 2248.745, 1818.062, 1387.822, 1018.535, 359.9004 };
   Double_t g_nwindows_cent3_fex1084[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent3_fey1084[8] = { 0, 0.002688341, 0.01869351, 0.05542495, 0.0828103, 0.09900925, 0.1192135, 0.04975598 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent3_fx1084,g_nwindows_cent3_fy1084,g_nwindows_cent3_fex1084,g_nwindows_cent3_fey1084);
   gre->SetName("g_nwindows_cent3");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent31084 = new TH1F("Graph_g_nwindows_cent31084","Graph",100,0,185.8);
   Graph_g_nwindows_cent31084->SetMinimum(1);
   Graph_g_nwindows_cent31084->SetMaximum(3423.879);
   Graph_g_nwindows_cent31084->SetDirectory(nullptr);
   Graph_g_nwindows_cent31084->SetStats(0);
   Graph_g_nwindows_cent31084->SetLineWidth(2);
   Graph_g_nwindows_cent31084->SetMarkerStyle(20);
   Graph_g_nwindows_cent31084->SetMarkerSize(1.2);
   Graph_g_nwindows_cent31084->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent31084->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent31084->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent31084->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent31084->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent31084->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent31084->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent31084->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent31084->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent31084->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent31084->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent31084->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent31084->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent31084->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent31084->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent31084->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent31084->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent31084->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent31084->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent31084->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent31084);
   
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
      tex = new TLatex(0.55,0.75,"6-8%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
