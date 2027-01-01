#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent34()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9079,227.8704,3638.478);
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
   
   Double_t g_nwindows_cent34_fx1115[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent34_fy1115[8] = { 1528.32, 1451.52, 2634.237, 2250.232, 1820.15, 1390.07, 1021.428, 360.9558 };
   Double_t g_nwindows_cent34_fex1115[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent34_fey1115[8] = { 0, 0, 0.001396299, 0.004524584, 0.00612639, 0.006911648, 0.007487079, 0.002962135 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent34_fx1115,g_nwindows_cent34_fy1115,g_nwindows_cent34_fex1115,g_nwindows_cent34_fey1115);
   gre->SetName("g_nwindows_cent34");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent341115 = new TH1F("Graph_g_nwindows_cent341115","Graph",100,0,185.8);
   Graph_g_nwindows_cent341115->SetMinimum(1);
   Graph_g_nwindows_cent341115->SetMaximum(3424.508);
   Graph_g_nwindows_cent341115->SetDirectory(nullptr);
   Graph_g_nwindows_cent341115->SetStats(0);
   Graph_g_nwindows_cent341115->SetLineWidth(2);
   Graph_g_nwindows_cent341115->SetMarkerStyle(20);
   Graph_g_nwindows_cent341115->SetMarkerSize(1.2);
   Graph_g_nwindows_cent341115->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent341115->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent341115->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent341115->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent341115->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent341115->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent341115->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent341115->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent341115->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent341115->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent341115->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent341115->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent341115->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent341115->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent341115->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent341115->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent341115->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent341115->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent341115->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent341115->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent341115);
   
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
      tex = new TLatex(0.55,0.75,"68-70%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
